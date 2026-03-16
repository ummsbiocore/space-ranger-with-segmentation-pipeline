$HOSTNAME = ""
params.outdir = 'results'  


if (!params.samplesheet){params.samplesheet = ""} 
if (!params.reference_genome){params.reference_genome = ""} 
if (!params.probe_set){params.probe_set = ""} 
if (!params.calculate_segmentation){params.calculate_segmentation = ""} 
// Stage empty file to be used as an optional input where required
ch_empty_file_1 = file("$baseDir/.emptyfiles/NO_FILE_1", hidden:true)
ch_empty_file_2 = file("$baseDir/.emptyfiles/NO_FILE_2", hidden:true)

if (params.samplesheet){
   Channel.fromPath(params.samplesheet, type: 'any').map{ file -> tuple(file.baseName, file) }.set{g_10_0_g_27}
(g_10_1_g_30) = [g_10_0_g_27]
} else {
	g_10_0_g_27 = Channel.empty()
	g_10_1_g_30 = Channel.empty()
}
g_31_0_g_30 = file(params.reference_genome, type: 'any')
g_32_2_g_30 = file(params.probe_set, type: 'any')
Channel.value(params.calculate_segmentation).set{g_46_1_g_27}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 30
    $MEMORY = 120
}
//* platform
//* platform
//* autofill

process SpaceRanger_Segment {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${sample_id}\/${sample_id}.mri.tgz$/) "segment_tgz/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /microscope.brightfield_image.tif$/) "outputImage/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /websummary.html$/) "outputHTML/$filename"}
input:
 tuple val(sample_id), file(fastq_1), file(fastq_2), file(target_cytassist_img), file(target_microscope_image), file(custom_alignment), file(custom_segmentation_mask)
 val calculate_segmentation

output:
 tuple val(sample_id), file("${sample_id}/${sample_id}.mri.tgz") ,optional:true  ,emit:g_27_output_tgz00 
 path "microscope.brightfield_image.tif"  ,emit:g_27_tiff_file13_g_30 
 path "websummary.html" ,optional:true  ,emit:g_27_outputHTML22 
 path "nucleus_instance_mask.tiff" ,optional:true  ,emit:g_27_tiff_file34_g_30 
 path "nucleus_segmentations.geojson" ,optional:true  ,emit:g_27_json45_g_30 

container "quay.io/viascientific/spaceranger:4.0.1"

script:

if (!target_microscope_image || !target_microscope_image.exists() || target_microscope_image.size() == 0) {
	error "Required microscope image is missing or empty: ${target_microscope_image}"
}

// Paths
rawImg = target_microscope_image.toString()
// strip .gz if present, to form decompressed filename
imgFile = rawImg.replaceFirst(/\.gz$/, '')

// Resources
localmem = task.memory.toGiga().intValue()
localcores = task.cpus - 2

// Custom mask handling
custom_mask_path = ""
if (calculate_segmentation.equals("no")) {
	if (!custom_segmentation_mask || !custom_segmentation_mask.exists() || custom_segmentation_mask.size() == 0) {
		error "calculate_segmentation is 'no' but no custom_mask provided for sample '${sample_id}' in the samplesheet"
	}
	custom_mask_path = custom_segmentation_mask.toString()
}

println "FASTQ 1: $fastq_1\nFASTQ 2: $fastq_2"

"""
echo "=======Prepare Reads======="
# The following naming for FASTQ files is expected {sample_id}_S1_L00[Lane Number]_[Read Type]_001.fastq.gz

mkdir READS

set -- $fastq_1; n1=\$#
set -- $fastq_2; n2=\$#
[ "\$n1" -eq "\$n2" ] || { echo "Mismatch: R1=\$n1 R2=\$n2"; exit 1; }

if [ "\$n1" -gt 1 ]; then
  cat $fastq_1 > READS/"$sample_id"_S1_R1_001.fastq.gz
fi

if [ "\$n1" -eq 1 ]; then
  r1_first=\$(printf '%s\n' $fastq_1 | head -n1)
  if [ "\$r1_first" != "${sample_id}"_S1_R1_001.fastq.gz ]; then
    cp -L -- "\$r1_first" "READS/${sample_id}_S1_R1_001.fastq.gz"
  else
    cp -L -- "\$r1_first" READS/
  fi
fi

if [ "\$n2" -gt 1 ]; then
  cat $fastq_2 > READS/"$sample_id"_S1_R2_001.fastq.gz
fi

if [ "\$n2" -eq 1 ]; then
  r2_first=\$(printf '%s\n' $fastq_2 | head -n1)
  if [ "\$r2_first" != "${sample_id}"_S1_R2_001.fastq.gz ]; then
    cp -L -- "\$r2_first" "READS/${sample_id}_S1_R2_001.fastq.gz"
  else
    cp -L -- "\$r2_first" READS/
  fi
fi

ls -l READS


echo "=======Variables======="
echo "Sample name: $sample_id"

echo "Spaceranger count requested cores: $localcores"
echo "Spaceranger count requested memory: $localmem"

echo "=======Microscope Image handling======="

if [[ "$rawImg" == *.gz ]]; then
    echo "Gunzip Microscope image"
    gunzip -c "$rawImg" > "$imgFile"
else
	echo "Microscope image already uncompressed"
	if [[ "$rawImg" != "$imgFile" ]]; then
		cp "$rawImg" "$imgFile"
	fi
fi

if [[ "$calculate_segmentation" == "yes" ]]; then
	echo "=======Running Spaceranger Segment======="
	spaceranger segment \
		--localcores "$localcores" \
		--localmem "$localmem" \
		--disable-ui \
		--max-nucleus-diameter-px 256 \
		--id "$sample_id" \
		--tissue-image "$imgFile"

	cp "$imgFile" "microscope.brightfield_image.tif"

	cp "${sample_id}/outs/nucleus_instance_mask.tiff" .
	cp "${sample_id}/outs/websummary.html" .
	cp "${sample_id}/outs/nucleus_segmentations.geojson" .
else
	echo "=======Using Custom Segmentation Mask======="
	echo "Custom mask file: $custom_mask_path"

	cp "$imgFile" "microscope.brightfield_image.tif"

	if [[ "$custom_mask_path" == *.tiff ]] || [[ "$custom_mask_path" == *.tif ]]; then
		if [[ "\$(basename "$custom_mask_path")" != "nucleus_instance_mask.tiff" ]]; then
			cp "$custom_mask_path" nucleus_instance_mask.tiff
			echo "Copied TIFF mask to nucleus_instance_mask.tiff"
		else
			echo "TIFF mask already named nucleus_instance_mask.tiff, no copy needed"
		fi
	elif [[ "$custom_mask_path" == *.geojson ]]; then
		if [[ "\$(basename "$custom_mask_path")" != "nucleus_segmentations.geojson" ]]; then
			cp "$custom_mask_path" nucleus_segmentations.geojson
			echo "Copied GeoJSON mask to nucleus_segmentations.geojson"
		else
			echo "GeoJSON mask already named nucleus_segmentations.geojson, no copy needed"
		fi
	else
		echo "ERROR: Unsupported mask format: $custom_mask_path"
		echo "Supported formats: .tiff, .tif, .geojson"
		exit 1
	fi
fi

"""

}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 30
    $MEMORY = 200
}
//* autofill

process Space_Ranger_Count {

input:
 path reference_genome
 tuple val(sample_id), file(fastq_1), file(fastq_2), file(target_cytassist_img), file(target_microscope_image), file(custom_alignment)
 path probe_set
 path microscope_brightfield_tiff
 path nucleus_mask_tiff
 path nucleus_geojson

output:
 tuple val(sample_id), file("${sample_id}.tar.gz")  ,emit:g_30_space_ranger_out_targz00_g_33 

container "quay.io/viascientific/spaceranger:4.0.1"

script:

nuc_expan_dist = params.Space_Ranger_Count.nuc_expan_dist

fname = custom_alignment ? (custom_alignment as Path).fileName.toString() : ''
do_custom_alignment = (fname ==~ /input\.\d+/) ? 'no' : 'yes'

in_cyt_assist = target_cytassist_img.toString().replaceFirst(/\.gz$/, '')

println "FASTQ 1: $fastq_1\nFASTQ 2: $fastq_2"

localmem = task.memory.toGiga().intValue()
localcores = task.cpus - 2

"""
echo "=======Prepare Reads======="
# The following naming for FASTQ files is expected {sample_id}_S1_L00[Lane Number]_[Read Type]_001.fastq.gz

mkdir READS

set -- $fastq_1; n1=\$#
set -- $fastq_2; n2=\$#
[ "\$n1" -eq "\$n2" ] || { echo "Mismatch: R1=\$n1 R2=\$n2"; exit 1; }

if [ "\$n1" -gt 1 ]; then
  cat $fastq_1 > READS/"$sample_id"_S1_R1_001.fastq.gz
fi

if [ "\$n1" -eq 1 ]; then
  r1_first=\$(printf '%s\n' $fastq_1 | head -n1)
  if [ "\$r1_first" != "${sample_id}"_S1_R1_001.fastq.gz ]; then
    cp -L -- "\$r1_first" "READS/${sample_id}_S1_R1_001.fastq.gz"
  else
    cp -L -- "\$r1_first" READS/
  fi
fi

if [ "\$n2" -gt 1 ]; then
  cat $fastq_2 > READS/"$sample_id"_S1_R2_001.fastq.gz
fi

if [ "\$n2" -eq 1 ]; then
  r2_first=\$(printf '%s\n' $fastq_2 | head -n1)
  if [ "\$r2_first" != "${sample_id}"_S1_R2_001.fastq.gz ]; then
    cp -L -- "\$r2_first" "READS/${sample_id}_S1_R2_001.fastq.gz"
  else
    cp -L -- "\$r2_first" READS/
  fi
fi

ls -l READS

echo "=======Variables======="
echo "Sample name: $sample_id"

echo "Spaceranger count requested cores: $localcores"
echo "Spaceranger count requested memory: $localmem"

echo "======= Select Mask File ======="
# Auto-detect: use whichever mask file was produced by the segment process.
# When spaceranger segment runs, both exist; with a custom mask, only one does.
if [[ -s "$nucleus_geojson" ]]; then
	echo "→ Using GeoJSON mask: $nucleus_geojson"
	custom_mask="$nucleus_geojson"
elif [[ -s "$nucleus_mask_tiff" ]]; then
	echo "→ Using TIFF mask: $nucleus_mask_tiff"
	custom_mask="$nucleus_mask_tiff"
else
	echo "ERROR: No valid segmentation mask found."
	echo "  GeoJSON: $nucleus_geojson (exists: \$([ -f "$nucleus_geojson" ] && echo yes || echo no))"
	echo "  TIFF:    $nucleus_mask_tiff (exists: \$([ -f "$nucleus_mask_tiff" ] && echo yes || echo no))"
	exit 1
fi

echo "=======Extract Cytassist archive======="

if [[ "$target_cytassist_img" == *.gz ]]; then
    echo "Gunzip CytAssist image"
    gunzip -c "$target_cytassist_img" > "$in_cyt_assist"
fi

echo "=======Preparing reference======="
echo "Reference: $reference_genome"
mkdir REF
tar -C REF/ --strip-components=1 -xzf $reference_genome

echo "=======Checking custom alignmen parameters======="
echo "Custom alignment raw: $custom_alignment"
echo "Custom Alignment Argument will be performer: $do_custom_alignment"

echo "=======Running Spaceranger======="

if [[ "$do_custom_alignment" == "yes" ]]; then
	echo "Executing with custom alignment file from user"
	spaceranger count \
		--id="${sample_id}" \
    	--sample="$sample_id" \
		--transcriptome="REF" \
		--fastqs="READS" \
		--probe-set="$probe_set" \
		--image="$microscope_brightfield_tiff" \
		--custom-segmentation-file="\$custom_mask" \
		--nucleus-expansion-distance-micron="$nuc_expan_dist" \
		--cytaimage="$in_cyt_assist" \
		--loupe-alignment="$custom_alignment" \
		--localcores="$localcores" \
		--localmem="$localmem" \
		--disable-ui \
		--create-bam=false
else
	echo "Executing without custom alignment file from user"
	spaceranger count \
		--id="${sample_id}" \
    	--sample="$sample_id" \
		--transcriptome="REF" \
		--fastqs="READS" \
		--probe-set="$probe_set" \
		--image="$microscope_brightfield_tiff" \
		--custom-segmentation-file="\$custom_mask" \
		--nucleus-expansion-distance-micron="$nuc_expan_dist" \
		--cytaimage="$in_cyt_assist" \
		--localcores="$localcores"\
		--localmem="$localmem" \
		--disable-ui \
		--create-bam=false
fi

echo "=======Processing Spaceranger outputs======="
tar --no-same-owner -zcf ${sample_id}.tar.gz ${sample_id}

"""

}

// Defaults requirements from: https://www.10xgenomics.com/support/software/space-ranger/downloads/space-ranger-system-requirements
// TODO: Set requirements to: 32 cores and 128 memory
//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 8
    $MEMORY = 20
}
//* platform
//* platform
//* autofill

process space_ranger_adapter {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${name}_web_summary.html$/) "web_summary/$filename"}
input:
 tuple val(name), path(in_targz)

output:
 path "${name}_cloupe.cloupe"  ,emit:g_33_cloupe00 
 tuple val(name), file("${name}_feature_slice.h5")  ,emit:g_33_h5_file11 
 path "${name}_web_summary.html"  ,emit:g_33_outputFileHTML22 
 path "${name}_metrics_summary.csv"  ,emit:g_33_outFileTSV33 
 tuple val(name), file("${name}_spatial")  ,emit:g_33_outputDir44 
 tuple val(name), file("${name}_molecule_info.h5")  ,emit:g_33_h5_file55 
 tuple val(name), file("${name}_filtered_feature_bc_matrix.h5")  ,emit:g_33_h5_file66 
 tuple val(name), file("${name}_raw_feature_bc_matrix.h5")  ,emit:g_33_h5_file77 
 path "${name}_outs"  ,emit:g_33_outputDir88 

container "quay.io/viascientific/spaceranger:4.0.1"

script:

sample_name = name
"""
echo "=======Prepare Outputs======="
echo "Sample Name: $sample_name"

mkdir $sample_name
tar -C $sample_name --strip-components=1 -xzf $in_targz


ls -l $sample_name
echo "Sample output dir" && ls -l ${sample_name}/outs

echo "=======Processing Spaceranger outputs======="
mv ${sample_name}/outs ${name}_outs
rm -rf ${sample_name}

# Metrics
cp ${name}_outs/web_summary.html ${name}_web_summary.html
cp ${name}_outs/metrics_summary.csv "${name}_metrics_summary.csv"

cp ${name}_outs/molecule_info.h5 ${name}_molecule_info.h5

# Moving Standard resolution 008um h5 files
cp ${name}_outs/binned_outputs/square_008um/filtered_feature_bc_matrix.h5 ${name}_filtered_feature_bc_matrix.h5
cp ${name}_outs/binned_outputs/square_008um/raw_feature_bc_matrix.h5 ${name}_raw_feature_bc_matrix.h5

# Visium HD special h5 file for 2um processing: https://www.10xgenomics.com/support/software/space-ranger/latest/analysis/outputs/space-ranger-feature-slice-h5
cp ${name}_outs/feature_slice.h5 ${name}_feature_slice.h5

# Spatial outputs
cp -r ${name}_outs/spatial ${name}_spatial

# Cloupe 8um data
cp ${name}_outs/binned_outputs/square_008um/cloupe.cloupe ${name}_cloupe.cloupe

"""

}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 1
    $MEMORY = 30
}
//* autofill

process Spaceranger_to_AnnData {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /.*.h5ad$/) "h5ad/$filename"}
input:
 tuple val(sample_name), path(in_targz)
 path nucleus_instance_mask

output:
 path "*.h5ad"  ,emit:g_39_h5ad00_g_38 

container 'quay.io/viascientific/spatial_visium_python:1.0.0'

script:

target_bin_size = params.Spaceranger_to_AnnData.target_bin_size
mask_type = params.Spaceranger_to_AnnData.mask_type

"""
mkdir $sample_name
tar -C $sample_name --strip-components=1 -xzf $in_targz

mkdir out_anndata

cp ${nucleus_instance_mask} ${sample_name}/outs/segmented_outputs/

visium_scanpy_pipeline.py \
    --input-dir ${sample_name}/outs \
    --output-dir out_anndata \
    --sample-id ${sample_name} \
    --target-bin ${target_bin_size} \
    --mask-type ${mask_type}

cp out_anndata/*.h5ad ./
"""

}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 10
    $MEMORY = 40
}
//* platform
//* platform
//* autofill

process spatial_h5ad_to_seurat {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /.*.rds$/) "seuratrds/$filename"}
input:
 path in_h5ad

output:
 path "*.rds"  ,emit:g_38_rdsFile00 

container 'quay.io/viascientific/schard:1.0.3'

script:

"""
input_file="${in_h5ad}"
out_base_name="\${input_file##*/}"
out_base_name="\${out_base_name%_processed.h5ad}"

echo "RDS will be saved with the basename \$out_base_name"

Rscript -e "library(schard); seurat_obj <- schard::h5ad2seurat_spatial('\$input_file'); saveRDS(seurat_obj, '\$out_base_name.rds')"
"""


}


process CellCharter_Segmentation {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /.*_cellcharter.h5ad$/) "CellCharter_h5ad/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /.*_cluster_stability.pdf$/) "cluster_stability_report/$filename"}
input:
 path h5ad_file

output:
 path "*_cellcharter.h5ad"  ,emit:g_43_h5ad00 
 path "*_cluster_stability.pdf"  ,emit:g_43_outputFilePdf11 

container 'quay.io/viascientific/spatial-cellcharter:1.0.0'

when:
(params.run_cellcharter && (params.run_cellcharter == "yes"))

script:
n_layers = params.CellCharter_Segmentation.n_layers
min_clusters = params.CellCharter_Segmentation.min_clusters
max_clusters = params.CellCharter_Segmentation.max_clusters
max_runs = params.CellCharter_Segmentation.max_runs
convergence_tol = params.CellCharter_Segmentation.convergence_tol
coord_type = params.CellCharter_Segmentation.coord_type
delaunay = params.CellCharter_Segmentation.delaunay
percentile = params.CellCharter_Segmentation.percentile

//* @style @multicolumn:{n_layers, min_clusters, max_clusters, max_runs},{convergence_tol, coord_type, delaunay, percentile}
"""
#!/usr/bin/env python3
# =============================================================================
# CellCharter Spatial Clustering Workflow
# =============================================================================

import glob
import os
import re
import anndata as ad
import squidpy as sq
import cellcharter as cc
import scanpy as sc
import scvi
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from lightning.pytorch import seed_everything

# -----------------------------------------------------------------------------
# Parameters from Nextflow
# -----------------------------------------------------------------------------

h5ad_glob       = "${h5ad_file}"
n_layers        = int("${n_layers}")
min_clusters    = int("${min_clusters}")
max_clusters    = int("${max_clusters}")
max_runs        = int("${max_runs}")
convergence_tol = float("${convergence_tol}")
random_seed     = int("12345")
coord_type      = "${coord_type}"
delaunay        = "${delaunay}" == "True"
percentile      = int("${percentile}")

# Hard-coded sample column name
SAMPLE_COL = "sample"

print("==============================================")
print("CellCharter Spatial Clustering Workflow")
print("==============================================")
print(f"H5AD glob:         {h5ad_glob}")
print(f"Sample column:     {SAMPLE_COL}")
print(f"Neighbor layers:   {n_layers}")
print(f"Cluster range:     ({min_clusters}, {max_clusters})")
print(f"Max runs:          {max_runs}")
print(f"Convergence tol:   {convergence_tol}")
print(f"Random seed:       {random_seed}")
print(f"Coord type:        {coord_type}")
print(f"Delaunay:          {delaunay}")
print(f"Percentile:        {percentile}")
print("==============================================")

# -----------------------------------------------------------------------------
# Set random seeds for reproducibility
# -----------------------------------------------------------------------------

seed_everything(random_seed)
scvi.settings.seed = random_seed

# -----------------------------------------------------------------------------
# Helper functions
# -----------------------------------------------------------------------------

def get_sample_name(filepath):
    # Extract sample name from filepath like '{sample}_processed.h5ad'
    basename = os.path.basename(filepath)
    # Remove _processed.h5ad suffix
    sample_name = re.sub("_processed\\\\.h5ad\$", "", basename, flags=re.IGNORECASE)
    # Fallback: just remove .h5ad
    if sample_name == basename:
        sample_name = re.sub("\\\\.h5ad\$", "", basename, flags=re.IGNORECASE)
    return sample_name

def ensure_counts_layer(adata):
    # Ensure a counts layer exists with raw integer counts
    # Check for existing counts layers
    for layer_name in ['counts', 'raw_counts', 'raw']:
        if layer_name in adata.layers:
            layer_data = adata.layers[layer_name]
            # Validate it contains integers
            if hasattr(layer_data, 'data'):
                is_integer = np.allclose(layer_data.data, np.round(layer_data.data))
            else:
                is_integer = np.allclose(layer_data, np.round(layer_data))

            if is_integer:
                print(f"  Using existing layer '{layer_name}' as counts")
                if layer_name != 'counts':
                    adata.layers['counts'] = adata.layers[layer_name]
                return True
            else:
                print(f"  Warning: layer '{layer_name}' exists but contains non-integer values, skipping")

    # Fall back to .raw if no counts layer found
    if adata.raw is not None:
        raw_X = adata.raw.X
        # Validate .raw contains integers
        if hasattr(raw_X, 'data'):
            is_integer = np.allclose(raw_X.data, np.round(raw_X.data))
        else:
            is_integer = np.allclose(raw_X, np.round(raw_X))

        if is_integer:
            print("  Copying raw counts from .raw.X to layers['counts']")
            adata.layers['counts'] = raw_X.copy()
            return True
        else:
            raise ValueError("adata.raw.X does not contain integer counts (appears normalized)")

    raise ValueError("No raw counts found in layers (counts/raw_counts/raw) or .raw")

def ensure_sample_column(adata, sample_name):
    # Ensure sample column exists in obs
    if SAMPLE_COL not in adata.obs.columns:
        print(f"  Creating '{SAMPLE_COL}' column with value '{sample_name}'")
        adata.obs[SAMPLE_COL] = sample_name
    else:
        print(f"  Using existing '{SAMPLE_COL}' column")
    adata.obs[SAMPLE_COL] = adata.obs[SAMPLE_COL].astype('category')

def ensure_spatial_coords(adata):
    # Ensure spatial coordinates exist in obsm
    if 'spatial' in adata.obsm:
        print(f"  Using existing obsm['spatial'] with shape {adata.obsm['spatial'].shape}")
        return True
    else:
        raise ValueError("No spatial coordinates found in obsm['spatial']")

# -----------------------------------------------------------------------------
# 1. Load h5ad files
# -----------------------------------------------------------------------------

h5ad_files = sorted(glob.glob(h5ad_glob))
if len(h5ad_files) == 0:
    raise FileNotFoundError(f"No h5ad files found matching glob pattern: {h5ad_glob}")

print(f"\\nFound {len(h5ad_files)} h5ad file(s):")

adatas = []
sample_names = []

for f in h5ad_files:
    sample_name = get_sample_name(f)
    sample_names.append(sample_name)
    print(f"\\n  Loading: {f}")
    print(f"  Sample name: {sample_name}")

    a = sc.read_h5ad(f)
    print(f"  Shape: {a.n_obs} cells x {a.n_vars} features")

    # Ensure counts layer
    ensure_counts_layer(a)

    # Ensure sample column
    ensure_sample_column(a, sample_name)

    # Ensure spatial coordinates
    ensure_spatial_coords(a)

    adatas.append(a)

# Concatenate if multiple files
if len(adatas) > 1:
    print(f"\\nConcatenating {len(adatas)} samples...")
    adata = ad.concat(adatas, axis=0, merge='same', join='inner', index_unique='_')
    output_sample_name = "merged"
else:
    adata = adatas[0]
    output_sample_name = sample_names[0]

print(f"\\nFinal AnnData: {adata.n_obs} cells x {adata.n_vars} features")

# -----------------------------------------------------------------------------
# 2. scVI latent representation
# -----------------------------------------------------------------------------

print(f"\\nSetting up scVI with batch_key='{SAMPLE_COL}'...")
scvi.model.SCVI.setup_anndata(
    adata,
    layer="counts",
    batch_key=SAMPLE_COL,
)

model = scvi.model.SCVI(adata)
print("Training scVI model...")
model.train(early_stopping=True, enable_progress_bar=True)
adata.obsm['X_scVI'] = model.get_latent_representation(adata).astype(np.float32)
print(f"scVI latent representation shape: {adata.obsm['X_scVI'].shape}")

# -----------------------------------------------------------------------------
# 3. Spatial neighbors
# -----------------------------------------------------------------------------

print(f"\\nComputing spatial neighbors (coord_type='{coord_type}', delaunay={delaunay}, percentile={percentile})...")
sq.gr.spatial_neighbors(
    adata,
    library_key=SAMPLE_COL,
    coord_type=coord_type,
    delaunay=delaunay,
    spatial_key='spatial',
    percentile=percentile,
)
print("Spatial neighbors computed.")

# -----------------------------------------------------------------------------
# 4. Remove long links (commented out per user request)
# -----------------------------------------------------------------------------

# cc.gr.remove_long_links(adata)

# -----------------------------------------------------------------------------
# 5. Aggregate neighbors
# -----------------------------------------------------------------------------

print(f"\\nAggregating neighbors (n_layers={n_layers})...")
cc.gr.aggregate_neighbors(
    adata,
    n_layers=n_layers,
    use_rep='X_scVI',
    out_key='X_cellcharter',
    sample_key=SAMPLE_COL,
)
print(f"Aggregated representation shape: {adata.obsm['X_cellcharter'].shape}")

# -----------------------------------------------------------------------------
# 6. ClusterAutoK
# -----------------------------------------------------------------------------

print(f"\\nRunning ClusterAutoK (n_clusters=({min_clusters},{max_clusters}), max_runs={max_runs})...")
autok = cc.tl.ClusterAutoK(
    n_clusters=(min_clusters, max_clusters),
    max_runs=max_runs,
    convergence_tol=convergence_tol,
)
autok.fit(adata, use_rep='X_cellcharter')

stability_path = f"{output_sample_name}_cluster_stability.pdf"
print(f"Saving stability plot to {stability_path}...")
cc.pl.autok_stability(autok, save=stability_path)

adata.obs['cluster_cellcharter'] = autok.predict(adata, use_rep='X_cellcharter')
n_final = adata.obs['cluster_cellcharter'].nunique()
print(f"ClusterAutoK selected {n_final} clusters.")

# -----------------------------------------------------------------------------
# 7. Save annotated h5ad
# -----------------------------------------------------------------------------

output_h5ad = f"{output_sample_name}_cellcharter.h5ad"
print(f"\\nSaving annotated AnnData to {output_h5ad}...")
adata.write(output_h5ad)

print("\\n==============================================")
print("CellCharter workflow complete!")
print(f"  Stability plot: {stability_path}")
print(f"  Annotated h5ad: {output_h5ad}")
print(f"  Total cells:    {adata.n_obs}")
print(f"  Clusters found: {n_final}")
print("==============================================")
"""


}


workflow {


SpaceRanger_Segment(g_10_0_g_27.map{i-> return i[1]}.splitCsv(header:true, sep:'\t').map{r->tuple(r.sample_name,file(r.fastq_1),file(r.fastq_2),file(r.cyt_assist_image),r.microscope_image?.trim()?file(r.microscope_image):null,r.custom_alignment?.trim()?file(r.custom_alignment):null,r.custom_mask?.trim()?file(r.custom_mask):null)}.groupTuple().map{sid,r1s,r2s,cyts,mics,aligns,masks->tuple(sid,r1s,r2s,cyts?.find{it},(mics?.findAll{it}?.unique())?:[],aligns?.find{it},masks?.find{it})},g_46_1_g_27)
g_27_output_tgz00 = SpaceRanger_Segment.out.g_27_output_tgz00
g_27_tiff_file13_g_30 = SpaceRanger_Segment.out.g_27_tiff_file13_g_30
g_27_outputHTML22 = SpaceRanger_Segment.out.g_27_outputHTML22
g_27_tiff_file34_g_30 = SpaceRanger_Segment.out.g_27_tiff_file34_g_30
(g_27_tiff_file31_g_39) = [g_27_tiff_file34_g_30]
g_27_json45_g_30 = SpaceRanger_Segment.out.g_27_json45_g_30

g_27_tiff_file34_g_30= g_27_tiff_file34_g_30.ifEmpty(ch_empty_file_1) 
g_27_json45_g_30= g_27_json45_g_30.ifEmpty(ch_empty_file_2) 


Space_Ranger_Count(g_31_0_g_30,g_10_1_g_30.map{i-> return i[1]}.splitCsv(header:true, sep:'\t').map{r->tuple(r.sample_name,file(r.fastq_1),file(r.fastq_2),file(r.cyt_assist_image),r.microscope_image?.trim()?file(r.microscope_image):null,r.custom_alignment?.trim()?file(r.custom_alignment):null)}.groupTuple().map{sid,r1s,r2s,cyts,mics,aligns->tuple(sid,r1s,r2s,cyts?.find{it},(mics?.findAll{it}?.unique())?:[],aligns?.find{it})},g_32_2_g_30,g_27_tiff_file13_g_30,g_27_tiff_file34_g_30,g_27_json45_g_30)
g_30_space_ranger_out_targz00_g_33 = Space_Ranger_Count.out.g_30_space_ranger_out_targz00_g_33
(g_30_space_ranger_out_targz00_g_39) = [g_30_space_ranger_out_targz00_g_33]


space_ranger_adapter(g_30_space_ranger_out_targz00_g_33)
g_33_cloupe00 = space_ranger_adapter.out.g_33_cloupe00
g_33_h5_file11 = space_ranger_adapter.out.g_33_h5_file11
g_33_outputFileHTML22 = space_ranger_adapter.out.g_33_outputFileHTML22
g_33_outFileTSV33 = space_ranger_adapter.out.g_33_outFileTSV33
g_33_outputDir44 = space_ranger_adapter.out.g_33_outputDir44
g_33_h5_file55 = space_ranger_adapter.out.g_33_h5_file55
g_33_h5_file66 = space_ranger_adapter.out.g_33_h5_file66
g_33_h5_file77 = space_ranger_adapter.out.g_33_h5_file77
g_33_outputDir88 = space_ranger_adapter.out.g_33_outputDir88


Spaceranger_to_AnnData(g_30_space_ranger_out_targz00_g_39,g_27_tiff_file31_g_39)
g_39_h5ad00_g_38 = Spaceranger_to_AnnData.out.g_39_h5ad00_g_38
(g_39_h5ad00_g_43) = [g_39_h5ad00_g_38]


spatial_h5ad_to_seurat(g_39_h5ad00_g_38)
g_38_rdsFile00 = spatial_h5ad_to_seurat.out.g_38_rdsFile00


if (!((params.run_cellcharter && (params.run_cellcharter == "yes")))){
g_39_h5ad00_g_43.set{g_43_h5ad00}
g_43_outputFilePdf11 = Channel.empty()
} else {

CellCharter_Segmentation(g_39_h5ad00_g_43.collect())
g_43_h5ad00 = CellCharter_Segmentation.out.g_43_h5ad00
g_43_outputFilePdf11 = CellCharter_Segmentation.out.g_43_outputFilePdf11
}


}

workflow.onComplete {
println "##Pipeline execution summary##"
println "---------------------------"
println "##Completed at: $workflow.complete"
println "##Duration: ${workflow.duration}"
println "##Success: ${workflow.success ? 'OK' : 'failed' }"
println "##Exit status: ${workflow.exitStatus}"
}
