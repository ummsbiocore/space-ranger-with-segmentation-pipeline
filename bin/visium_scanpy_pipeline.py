#!/usr/bin/env python3
"""
visium_scanpy_pipeline.py

A command-line pipeline to load 10x Visium HD output (2µm segmented or binned at 8/16µm),
construct an AnnData, run QC, normalization, HVG selection, dimensionality reduction,
clustering, UMAP and save a processed .h5ad file ready for downstream analysis.

Created by Kyle (kyle@viascientific.com) and Ayush (ayush.praveen@viascientific.com)

Usage:
    python visium_scanpy_pipeline.py \
        --input-dir /path/to/samp/outs \
        --output-dir /path/to/results \
        --sample-id samp_id \
        --target-bin 8um \
        --mask-type tiff

Supported target-bin values: 2um, 8um, 16um
Supported mask-type values: geojson, tiff
"""
import os
import argparse
import json
import pandas as pd
import geopandas as gpd
import numpy as np
import scanpy as sc
import squidpy as sq

from skimage import io
from scipy import sparse
from scipy.sparse import issparse
from skimage.measure import regionprops


def main():
    p = argparse.ArgumentParser(
        description="Visium HD Scanpy/Squidpy processing pipeline"
    )
    p.add_argument("--input-dir",    dest="input_dir", required=True,
                   help="Path to the 'outs' folder of a Space Ranger run")
    p.add_argument("--output-dir",   dest="output_dir", required=True,
                   help="Directory where processed h5ad will be saved")
    p.add_argument("--sample-id",    dest="sample_id", required=True,
                   help="Library ID (e.g. VisiumHD_MouseBrain)")
    p.add_argument("--target-bin",   dest="target_bin", type=str, choices=['2µm','8µm','16µm'],
                   default='8µm', help="Bin size in µm (2 uses segmentation, others use binned outputs)")
    p.add_argument("--mask-type",    dest="mask_type", required=True, choices=['tiff','geojson'],
                   default='tiff', help="Cell segmentation file type")
    args = p.parse_args()

    outs = args.input_dir.rstrip(os.sep)
    lib  = args.sample_id
    tb   = args.target_bin
    maskt = args.mask_type

    # determine paths for counts and spatial data
    # strip um and make int
    tb = int(tb.rstrip("µm"))
    
    # set base paths accordingly
    bin_folder = f"square_{tb:03d}um"
    if tb == 2:
        base_path = os.path.join(outs, "segmented_outputs")
        counts_fp     = os.path.join(base_path, "filtered_feature_cell_matrix.h5")
        spatial_dir = os.path.join(base_path, "spatial")
        analysis_path = os.path.join(base_path, "analysis")
    else:
        base_path = os.path.join(outs, "binned_outputs", bin_folder) 
        counts_fp   = os.path.join(base_path, "filtered_feature_bc_matrix.h5")
        spatial_dir = os.path.join(base_path, "spatial")
        analysis_path = os.path.join(base_path, "analysis")
    
    # Load counts
    adata = sc.read_10x_h5(counts_fp, gex_only=True)
    adata.var_names_make_unique()
    print(f"   → AnnData with {adata.n_obs} observations × {adata.n_vars} genes")

    #  Spatial coordinates
    #    Space Ranger v1.4+ writes parquet by default; for now need to convert to csv
    if tb == 2:
        if maskt.lower() == "geojson":
            # ── GeoJSON branch ─────────────────────────────────────────
            geojson_fp = os.path.join(base_path, "cell_segmentations.geojson")
            gdf = gpd.read_file(geojson_fp)
            # build the obs index "cellid_000000123-1"
            gdf["obs_name"] = (
                "cellid_"
                + gdf["cell_id"].astype(int).astype(str).str.zfill(9)
                + "-1"
            )
            # subset + re‐index to match adata.obs_names
            gdf = gdf.set_index("obs_name").loc[adata.obs_names]
            centroids = gdf.geometry.centroid
            adata.obsm["spatial"] = np.vstack([centroids.x, centroids.y]).T
        
        elif maskt.lower() == "tiff":
            # ── TIFF branch ────────────────────────────────────────────
            mask_fp = os.path.join(base_path, "nucleus_instance_mask.tiff")
            label_img = io.imread(mask_fp)
            props = regionprops(label_img)
            coords = []
            obs_names = []
            for prop in props:
                lab_id = prop.label
                obs_name = f"cellid_{lab_id:09d}-1"
                # regionprops gives (row, col)
                y, x = prop.centroid
                obs_names.append(obs_name)
                coords.append((x, y))
            # build a DataFrame and align to adata.obs_names
            coord_df = pd.DataFrame(
                coords,
                index=obs_names,
                columns=["pxl_col_in_fullres", "pxl_row_in_fullres"],
            )
            coord_df = coord_df.loc[adata.obs_names]
            adata.obsm["spatial"] = coord_df.values

    else:
        parquet_path = os.path.join(spatial_dir, "tissue_positions.parquet")
        tp = pd.read_parquet(parquet_path)
        
        # Set barcode as index for spatial data
        tp = tp.set_index('barcode')
        
        # Check if we need to align the indices
        if not tp.index.equals(adata.obs_names):
            print(f"Aligning spatial coordinates: {len(tp)} positions for {len(adata.obs_names)} observations")
            # Find common indices
            common_indices = tp.index.intersection(adata.obs_names)
            print(f"Found {len(common_indices)} common indices")
            
            # Subset both to common indices
            adata = adata[common_indices].copy()
            tp = tp.loc[common_indices]
        
        adata.obsm['spatial'] = tp[['pxl_col_in_fullres','pxl_row_in_fullres']].values

    #  Images + scale factors
    hires = io.imread(os.path.join(spatial_dir, "tissue_hires_image.png"))
    lowres= io.imread(os.path.join(spatial_dir, "tissue_lowres_image.png"))
    sf_fp = os.path.join(spatial_dir, "scalefactors_json.json")
    with open(sf_fp) as f:
        sf = json.load(f)
    
    if tb == 2 and 'spot_diameter_fullres' not in sf.keys():
        print("Spot diameter not found in Segmented scalefactors file.") 
        print("Using Spot Diameter from binned scalefactors file for 2µm binned data")
        sf_fp_alt = os.path.join(outs, "binned_outputs", f"square_{tb:03d}um", "spatial", "scalefactors_json.json")
        with open(sf_fp_alt) as f_alt:
            sf_alt = json.load(f_alt)
            sf['spot_diameter_fullres'] = sf_alt['spot_diameter_fullres']
        f_alt.close()
    
    adata.uns['spatial'] = {
        lib: {
            "images": {"hires": hires, "lowres": lowres},
            "scalefactors": sf
        }
    }

    # to try and save memory/space, convert to a sparse matrix
    if not sparse.issparse(adata.X):
        adata.X = sparse.csc_matrix(adata.X)
    
    # backup/save raw counts in adata
    adata.raw = adata.copy()
    
    # QC metrics
    sc.pp.calculate_qc_metrics(adata, inplace=True)

    # Normalize & log-transform
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    #  HVG selection
    sc.pp.highly_variable_genes(
        adata,
        flavor='seurat',
        n_top_genes=2000,
        subset=False
    )

    # Scaling
    sc.pp.scale(adata, max_value=10, zero_center=False)

    #  PCA & neighborhood graph
    sc.tl.pca(adata, n_comps=30, svd_solver='arpack')
    sc.pp.neighbors(adata, n_pcs=30)

    #  Clustering + UMAP
    sc.tl.leiden(adata, resolution=0.6, key_added='clusters')
    sc.tl.umap(adata)

    if not sparse.issparse(adata.X):
        adata.X = sparse.csc_matrix(adata.X)

    adata.obs['sample'] = lib 

    #  Write out processed AnnData
    os.makedirs(args.output_dir, exist_ok=True)
    out_fp = os.path.join(args.output_dir, f"{lib}_processed.h5ad")
    adata.write(out_fp)
    print("Saved processed AnnData to", out_fp)


if __name__ == '__main__':
    main()