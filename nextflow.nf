$HOSTNAME = ""
params.outdir = 'results'  


if (!params.samplesheet){params.samplesheet = ""} 
if (!params.reference_genome){params.reference_genome = ""} 
if (!params.probe_set){params.probe_set = ""} 

if (params.samplesheet){
   Channel.fromPath(params.samplesheet, type: 'any').map{ file -> tuple(file.baseName, file) }.set{g_10_0_g_27}
(g_10_1_g_30) = [g_10_0_g_27]
} else {
	g_10_0_g_27 = Channel.empty()
	g_10_1_g_30 = Channel.empty()
}
g_31_0_g_30 = file(params.reference_genome, type: 'any')
g_32_2_g_30 = file(params.probe_set, type: 'any')

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 30
    $MEMORY = 120
}
//* platform
//* platform
//* autofill

process SpaceRanger_Segment {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /microscope.brightfield_image.tif$/) "outputImage/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /websummary.html$/) "outputHTML/$filename"}
input:
 tuple val(sample_id), file(fastq_1), file(fastq_2), file(target_cytassist_img), file(target_microscope_image), file(custom_alignment)

output:
 tuple val(sample_id), file("${sample_id}/${sample_id}.mri.tgz")  ,emit:g_27_output_tgz00 
 path "microscope.brightfield_image.tif"  ,emit:g_27_tiff_file13_g_30 
 path "websummary.html"  ,emit:g_27_outputHTML22 
 path "nucleus_instance_mask.tiff"  ,emit:g_27_tiff_file34_g_30 
 path "nucleus_segmentations.geojson"  ,emit:g_27_json45_g_30 

container "quay.io/kyle92/spaceranger:4.0.1"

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

"""
echo "=======Variables======="
echo "Sample name: $sample_id"

mkdir -p "${sample_id}"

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

"""

}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 30
    $MEMORY = 120
}
//* platform
//* platform
//* autofill

process Space_Ranger_Count {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${sample_id}.tar.gz$/) "output_targz/$filename"}
input:
 path reference_genome
 tuple val(sample_id), file(fastq_1), file(fastq_2), file(target_cytassist_img), file(target_microscope_image)
 path probe_set
 path microscope_brightfield_tiff
 path nucleus_mask_tiff
 path nucleus_geojson

output:
 tuple val(sample_id), file("${sample_id}.tar.gz")  ,emit:g_30_space_ranger_out_targz00_g_33 

container "quay.io/kyle92/spaceranger:4.0.1"

script:

nuc_expan_dist = params.Space_Ranger_Count.nuc_expan_dist
mask_type = params.Space_Ranger_Count.mask_type
//* @style @multicolumn:{nuc_expan_dist, mask_type}

in_cyt_assist = target_cytassist_img.toString().replaceFirst(/\.gz$/, '')

println "FASTQ 1: $fastq_1\nFASTQ 2: $fastq_2"
mvReads = "mv $fastq_1 $fastq_2 READS/"

localmem = task.memory.toGiga().intValue()
localcores = task.cpus - 2

"""
echo "=======Prepare Reads======="
# The following naming for FASTQ files is expected {sample_id}_S1_L00[Lane Number]_[Read Type]_001.fastq.gz

mkdir READS
$mvReads

ls -l READS

echo "=======Variables======="
echo "Sample name: $sample_id"

echo "Spaceranger count requested cores: $localcores"
echo "Spaceranger count requested memory: $localmem"

echo "======= Select Mask File ======="
if [[ "$mask_type" == "geojson" ]]; then
	echo "→ Using GeoJSON mask: $nucleus_geojson"
	custom_mask="$nucleus_geojson"
else
	echo "→ Using TIFF mask: $nucleus_mask_tiff"
	custom_mask="$nucleus_mask_tiff"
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

echo "=======Running Spaceranger======="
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


workflow {


SpaceRanger_Segment(g_10_0_g_27.map{i-> return i[1]}.splitCsv(header: true, sep: '\t').map { line -> tuple(line.sample_name, file(line.fastq_1), file(line.fastq_2), file(line.cyt_assist_image), line.microscope_image?.trim()?file(line.microscope_image):null, line.custom_alignment?.trim()?file(line.custom_alignment):null )})
g_27_output_tgz00 = SpaceRanger_Segment.out.g_27_output_tgz00
g_27_tiff_file13_g_30 = SpaceRanger_Segment.out.g_27_tiff_file13_g_30
g_27_outputHTML22 = SpaceRanger_Segment.out.g_27_outputHTML22
g_27_tiff_file34_g_30 = SpaceRanger_Segment.out.g_27_tiff_file34_g_30
g_27_json45_g_30 = SpaceRanger_Segment.out.g_27_json45_g_30


Space_Ranger_Count(g_31_0_g_30,g_10_1_g_30.map{i-> return i[1]}.splitCsv(header: true, sep: '\t').map { line -> tuple(line.sample_name, file(line.fastq_1), file(line.fastq_2), file(line.cyt_assist_image), line.microscope_image?.trim()?file(line.microscope_image):null )},g_32_2_g_30,g_27_tiff_file13_g_30,g_27_tiff_file34_g_30,g_27_json45_g_30)
g_30_space_ranger_out_targz00_g_33 = Space_Ranger_Count.out.g_30_space_ranger_out_targz00_g_33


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


}

workflow.onComplete {
println "##Pipeline execution summary##"
println "---------------------------"
println "##Completed at: $workflow.complete"
println "##Duration: ${workflow.duration}"
println "##Success: ${workflow.success ? 'OK' : 'failed' }"
println "##Exit status: ${workflow.exitStatus}"
}
