This pipeline performs spatial cell binning and QC on 2um binned Visium HD data. It begins with spaceranger count to process raw FASTQ files, producing aligned gene expression matrices and image data. The pipeline then proceeds through a Papermill-executed Jupyter notebook which:
	•	Loads Visium HD data and metadata
	•	Scales the high-resolution H&E image to match spatial coordinates
	•	Applies destriping and StarDist-based cell segmentation
	•	Maps segmentation labels back onto spatial transcriptomics spots
	•	Converts spatial bins to single-cell approximations
	•	Performs cell- and gene-level filtering
	•	Calculates highly variable genes, normalization, and log-transformation
	•	Produces visualizations such as spatial plots, QC histograms, PCA/UMAP, and clustering
	•	Outputs a processed .h5ad file for downstream use in Python or R (e.g., Seurat via SeuratDisk)

User inputs such as microns_per_pixel, minimum genes/cells, and target image paths allow customization for different sample types and resolutions. Final outputs include HTML reports and an annotated AnnData object compatible with standard single-cell analysis tools.