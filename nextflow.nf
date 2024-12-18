$HOSTNAME = ""
params.outdir = 'results'  


if (!params.input_rds){params.input_rds = ""} 

g_2_0_g_7 = file(params.input_rds, type: 'any')

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 4
    $MEMORY = 64
}
//* platform
//* platform
//* autofill

process subset_seurat_object {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /subclustered_results.rds$/) "subsetted_rds/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /(.*.html|.*.Rmd)$/) "subclustering_report/$filename"}
input:
 path input_seurat_object

output:
 path "subclustered_results.rds"  ,emit:g_7_rdsFile00_g_10 
 path "{*.html,*.Rmd}"  ,emit:g_7_outputHTML11 

container 'quay.io/viascientific/subset-seurat:1.0.0'

script:

batch_value = params.subset_seurat_object.batch_value
filter_column = params.subset_seurat_object.filter_column
filter_value = params.subset_seurat_object.filter_value
normMethod = params.subset_seurat_object.normMethod
num_pc = params.subset_seurat_object.num_pc

//* @style @multicolumn:{batch_value, filter_column, filter_value},{normMethod,num_pc}

"""
build_subcluster_report.py --input-rds ${input_seurat_object} --batch-value ${batch_value} --column-name ${filter_column} --filter-value ${filter_value} --norm-method ${normMethod} --num-pc ${num_pc}
"""

}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 1
    $MEMORY = 60
}
//* platform
//* platform
//* autofill

process Create_h5ad {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /.*.h5ad$/) "h5ad_object/$filename"}
input:
 path seurat_obj

output:
 path "*.h5ad"  ,emit:g_10_h5ad_file00 

label 'scrna_seurat'

script:
"""
#!/usr/bin/env Rscript

# libraries
library(Seurat)
library(SeuratDisk)

# read data
seurat_obj <- readRDS("${seurat_obj}")

for (var in colnames(seurat_obj@meta.data)) {
  if (is.factor(seurat_obj@meta.data[,var])) {
    seurat_obj@meta.data[,var]=as.character(seurat_obj@meta.data[,var])
  }
}

# save h5ad file
seu_name <- gsub(".rds","","${seurat_obj}")
SaveH5Seurat(seurat_obj, filename = paste0(seu_name,".h5Seurat"))
Convert(paste0(seu_name,".h5Seurat"), dest = "h5ad")
"""


}


workflow {


subset_seurat_object(g_2_0_g_7)
g_7_rdsFile00_g_10 = subset_seurat_object.out.g_7_rdsFile00_g_10
g_7_outputHTML11 = subset_seurat_object.out.g_7_outputHTML11


Create_h5ad(g_7_rdsFile00_g_10)
g_10_h5ad_file00 = Create_h5ad.out.g_10_h5ad_file00


}

workflow.onComplete {
println "##Pipeline execution summary##"
println "---------------------------"
println "##Completed at: $workflow.complete"
println "##Duration: ${workflow.duration}"
println "##Success: ${workflow.success ? 'OK' : 'failed' }"
println "##Exit status: ${workflow.exitStatus}"
}
