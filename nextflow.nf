$HOSTNAME = ""
params.outdir = 'results'  


if (!params.samplesheet){params.samplesheet = ""} 

if (params.samplesheet){
   Channel.fromPath(params.samplesheet, type: 'any').map{ file -> tuple(file.baseName, file) }.set{g_10_0_g_27}
} else {
	g_10_0_g_27 = Channel.empty()
}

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
 path "microscope.brightfield_image.tif"  ,emit:g_27_tiff_file11 
 path "websummary.html"  ,emit:g_27_outputHTML22 
 path "nucleus_instance_mask.tiff"  ,emit:g_27_tiff_file33 
 path "nucleus_segmentations.geojson"  ,emit:g_27_json44 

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


workflow {


SpaceRanger_Segment(g_10_0_g_27.map{i-> return i[1]}.splitCsv(header: true, sep: '\t').map { line -> tuple(line.sample_name, file(line.fastq_1), file(line.fastq_2), file(line.cyt_assist_image), line.microscope_image?.trim()?file(line.microscope_image):null, line.custom_alignment?.trim()?file(line.custom_alignment):null )})
g_27_output_tgz00 = SpaceRanger_Segment.out.g_27_output_tgz00
g_27_tiff_file11 = SpaceRanger_Segment.out.g_27_tiff_file11
g_27_outputHTML22 = SpaceRanger_Segment.out.g_27_outputHTML22
g_27_tiff_file33 = SpaceRanger_Segment.out.g_27_tiff_file33
g_27_json44 = SpaceRanger_Segment.out.g_27_json44


}

workflow.onComplete {
println "##Pipeline execution summary##"
println "---------------------------"
println "##Completed at: $workflow.complete"
println "##Duration: ${workflow.duration}"
println "##Success: ${workflow.success ? 'OK' : 'failed' }"
println "##Exit status: ${workflow.exitStatus}"
}
