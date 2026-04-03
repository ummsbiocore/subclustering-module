#!/usr/bin/env python3

import sys, os, argparse, subprocess, csv
from collections import defaultdict
from textwrap import dedent
from multiprocessing import Pool

def main(args):

	build_report(args)

def build_report(args):
	output = []
	output.append(print_header(args))
	output.append(print_libraries())
	output.append(load_data())
	output.append(process_data())
	output.append(quality_control())
	output.append(pca())
	output.append(dimensionality_reduction())
	output.append(clustering(args.featured_genes))
	output.append(find_markers())
	output.append(session_info())
	write_output(output)
	run_markdown()

def print_header(args):

	if args.rerun_normalization:
		rerun_normalization = 'TRUE'
		rerun_variable_features = 'TRUE'
		rerun_scale_data = 'TRUE'
	else:
		rerun_normalization = 'FALSE'
		if args.rerun_variable_features:
			rerun_variable_features = 'TRUE'
			rerun_scale_data = 'TRUE'
		else:
			rerun_variable_features = 'FALSE'
			if args.rerun_scale_data:
				rerun_scale_data = 'TRUE'
			else:
				rerun_scale_data = 'FALSE'

	if not args.featured_genes is None:
		featured_genes = '\n  featured_genes: [%s]' % (', '.join(args.featured_genes))
	else:
		featured_genes = ''

	if args.only_positive_deg:
		only_positive_deg = 'TRUE'
	else:
		only_positive_deg = 'FALSE'	

	return(dedent(
	'''
	---
	title: "Subclustering Analysis"
	date: "`r Sys.Date()`"
	output:
	  html_document:
	    code_folding: hide
	params:
	  input_rds: "{}"
	  rerun_normalization: {}
	  rerun_variable_features: {}
	  rerun_scale_data: {}
	  norm_method: "{}"
	  npcs: {}
	  only_positive_deg: {}{}
	---
	''').format(args.input_rds, rerun_normalization, rerun_variable_features, rerun_scale_data, args.norm_method, args.num_pc, only_positive_deg, featured_genes).strip())

def print_libraries():
	
	return(dedent(
	'''
	```{r, load_libraries, message=FALSE, include=FALSE}
	suppressPackageStartupMessages({
	  library(Seurat)
	  library(dplyr)
	  library(harmony)
	  library(clustree)
	  library(knitr)
	})
	```'''))

def load_data():
	
	pre_filters = ' '.join(args.filter_values).replace(',', ' ').split(" ")
	cleaned_filters = [i for i in pre_filters if i != '']

	filters = []
	for i, column in enumerate(args.column_names):
		filters.append('%s %%in%% c(%s)' % (column, ','.join("'%s'" % (i) for i in cleaned_filters)))

	final_filter = ' & '.join(filters)

	return(dedent(
	'''
	```{{r load_data, warning=FALSE}}
	Data = readRDS(params$input_rds)
	selected_cells = rownames(Data@meta.data %>% filter({}))
	Data=subset(Data,cells=selected_cells)
	metadata_reduced = Data@meta.data %>% select(-starts_with("RNA_snn_res"), -seurat_clusters)
	Data@meta.data = metadata_reduced
	```''')).format(final_filter)

def process_data():

	return(dedent(
	'''
	```{r process_data, error=FALSE,warning=FALSE,message=FALSE,echo=FALSE}
	DefaultAssay(Data)="RNA"
	
	if (params$rerun_normalization) {
	  
	  if (params$norm_method == 'SCT') {
	    Data=SCTransform(Data)
	  } else {
	    Data=NormalizeData(Data,normalization.method=params$norm_method)
	  }
	}
	    
	if (params$rerun_normalization | params$rerun_variable_features) {
	  if (!(params$rerun_normalization & params$norm_method == 'SCT')) {
	    Data=FindVariableFeatures(Data)
	  }
	}
	 
	if (params$rerun_normalization | params$rerun_variable_features | params$rerun_scale_data) {
	  if (!(params$rerun_normalization & params$norm_method == 'SCT')) {
	    Data=ScaleData(Data)
	  }
	}
	
	Data=RunPCA(Data,npcs=params$npcs)
	ElbowpotData=data.frame(stdev=Data@reductions[["pca"]]@stdev,PCs=seq(1,length(Data@reductions[["pca"]]@stdev)))
	pc.changes=diff(diff(smooth(Data@reductions[["pca"]]@stdev)))
	pc.changes=abs(pc.changes)
	pc.changes=which(pc.changes>=mean(pc.changes))
	
	Data=RunTSNE(Data, check_duplicates = FALSE, dims = 1:(max(pc.changes)+2), reduction = "pca")
	Data=RunUMAP(Data,dims = 1:(max(pc.changes)+2), reduction = "pca")
	
	Data=FindNeighbors(Data,dims = 1:(max(pc.changes)+2), reduction ="pca")
	```'''))

def quality_control():
	
	return(dedent(
	'''
	# Quality Control {.tabset .tabset-pills}
	
	## Genes per Cell
	
	```{r qc_nFeature}
	VlnPlot(Data,"nFeature_RNA", group.by="sample", pt.size = 0) + NoLegend()
	```
	
	## UMIs per Cell
	
	```{r qc_nCount}
	VlnPlot(Data,"nCount_RNA", group.by="sample", pt.size = 0) + NoLegend()
	```
	
	## Percent Mitochondria per Cell
	
	```{r qc_MT}
	VlnPlot(Data,"percent.mt", group.by="sample", pt.size = 0) + NoLegend()
	```
	
	## Percent Ribosomal per Cell
	
	```{r qc_Ribosomal}
	VlnPlot(Data,"percent.ribo", group.by="sample", pt.size = 0) +NoLegend()
	```'''))

def pca():
	
	return(dedent(
	'''
	# Principal Component Analysis
	
	Genes that contribute the most to the top principle components are shown below:
	
	```{r pca}
	DimHeatmap(Data,dims = 1:10,nfeatures = 9,balanced = T,cells = 500,ncol = 3)
	
	ggplot(ElbowpotData,aes(x=PCs,y=stdev,label=PCs))+geom_point()+theme_bw()+geom_vline(xintercept = max(pc.changes)+2,color="darkred")+geom_vline(xintercept = params$npcs,color="green")
	```'''))

def dimensionality_reduction():
	
	return(dedent(
	'''
	# Dimensionality Reduction {.tabset .tabset-pills}
	
	## tSNE {.tabset}
	
	### Colored by Sample
	
	```{r tSNE_color_by_sample}
	if (length(unique(Data$sample))==1){
	  DimPlot(Data,reduction = "tsne")+NoLegend()
	} else {
	  DimPlot(Data,reduction = "tsne",group.by="sample") + theme(legend.text=element_text(size=7))
	}
	```
	
	### Split by Sample
	
	```{r tSNE_split_by_sample}
	if (length(unique(Data$sample))==1){
	  DimPlot(Data,reduction = "tsne")+NoLegend()
	} else {
	  DimPlot(Data,reduction = "tsne",split.by="sample",ncol=2)+NoLegend()
	}
	```
	
	## UMAP {.tabset}
	
	### Colored by Sample
	
	```{r umap_color_by_sample}
	if (length(unique(Data$sample))==1){
	  DimPlot(Data,reduction = "umap")+NoLegend()
	} else {
	  DimPlot(Data,reduction = "umap",group.by="sample") + theme(legend.text=element_text(size=7))
	}
	```
	
	### Split by Sample
	
	```{r umap_split_by_sample}
	if (length(unique(Data$sample))==1){
	  DimPlot(Data,reduction = "umap")+NoLegend()
	} else {
	  DimPlot(Data,reduction = "umap",split.by="sample",ncol=2)+NoLegend()
	}
	```'''))

def clustering(featured_genes):
	
	if not featured_genes is None:
		featured_genes_block_umap = dedent(
		'''

		cat('### Featured Genes\\n')
		FeaturePlot(Data, reduction='umap', features=params$featured_genes)''')
		featured_genes_block_tsne = dedent(
		'''

		cat('### Featured Genes\\n')
		FeaturePlot(Data, reduction='tsne', features=params$featured_genes)''')
	else:
		featured_genes_block_umap = ''
		featured_genes_block_tsne = ''

	return(dedent(
	'''
	# Clustering Visualization {{.tabset .tabset-pills}}
	
	```{{r clustering, results=FALSE}}
	# Parameter for Find Cluster algorithm, fix resolutions
	Data=FindClusters(Data,algorithm = 2,resolution = seq(2.0,0.1,-0.1))
	
	names=paste0(DefaultAssay(Data),"_snn_res.")
	SC3_Stability=clustree(Data,prefix = names)
	SC3_Stability.results=SC3_Stability$data
	SC3_Stability.results=SC3_Stability.results[,c(names,"sc3_stability")]
	colnames(SC3_Stability.results)[1]="resolution"
	SC3_Stability.results.mean=aggregate(sc3_stability~resolution,SC3_Stability.results,mean)
	colnames(SC3_Stability.results.mean)[2]="sc3_stability_mean"
	Idents(Data)=paste0(DefaultAssay(Data),"_snn_res.", max(as.numeric(as.character(SC3_Stability.results.mean$resolution))[SC3_Stability.results.mean$sc3_stability_mean==max(SC3_Stability.results.mean$sc3_stability_mean)]))
	  
	Data$seurat_clusters=Idents(Data)
	Idents(Data)="seurat_clusters"
	saveRDS(Data,"subclustered_results.rds")
	```
	
	## tSNE {{.tabset}}
	
	```{{r tSNE_cluster, results='asis'}}
	
	if (length(unique(Data$sample))>=1) {{
	  cat("### Full\\n")
	}}
	
	DimPlot(Data, reduction = "tsne")
	
	if (length(unique(Data$sample))>=1) {{
	  cat("### Split by Sample\\n")
	  DimPlot(Data, reduction="tsne", split.by="sample", ncol=2)
	}}{}
	```
	
	## UMAP {{.tabset}}
	
	```{{r UMAP_cluster, results='asis'}}
	
	if (length(unique(Data$sample))>=1) {{
	  cat("### Full\\n")
	}}
	
	DimPlot(Data, reduction="umap")
	
	if (length(unique(Data$sample))>=1) {{
	  cat("### Split by Sample\\n")
	  DimPlot(Data, reduction="umap", split.by="sample", ncol=2)
	}}{}
	```''')).format(featured_genes_block_tsne, featured_genes_block_umap)

def find_markers():

	return(dedent(
	'''
	# Cluster Markers {.tabset .tabset-dropdown}

	```{r, find_cluster_markers, message=FALSE, results='asis'}
	Data = NormalizeData(Data,assay = "RNA")
	cluster_markers = FindAllMarkers(Data, only.pos = params$only_positive_deg, assay = "RNA") %>% tibble::rownames_to_column("Markers") %>% select(-Markers) %>% relocate("gene")
	all_clusters = unique(cluster_markers$cluster)

	cluster_markers %>% mutate(cluster=as.numeric(as.character(cluster))) %>% mutate(significant = p_val_adj < .05) %>% arrange(-abs(avg_log2FC)) %>% arrange(-significant) %>% arrange(cluster) %>% select(-significant) %>% write.table( file="cluster_markers.tsv", quote = FALSE, row.names = FALSE, sep='\\t')

	for (i in all_clusters[order(all_clusters)]) {
	  cat(paste0("## Cluster ", i, "\\n"))
	  cat(paste0("The top 20 most significant markers for cluster ", i, ". See cluster_markers.tsv for complete list."))
	  print(
	    kable(cluster_markers %>% filter(cluster==i) %>% slice_head(n=20), digits=1000)
	  )
	}
	```'''))

def session_info():

	return(dedent(
	'''
	```{r, session_info, echo=FALSE, results='asis'}
	cat('# Session Info {.tabset .tabset-pills} \\n')
	cat('## Hide\\n')
	cat('## Show\\n')
	sessionInfo()
	```'''))

def write_output(output):

	with open('subclustering_report.Rmd', 'w') as out:
		out.write('\n'.join(output)) 

def run_markdown():

	cmd = "Rscript -e 'rmarkdown::render(\"subclustering_report.Rmd\", \"html_document\")'"
	proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, shell=True)
	(out, err) = proc.communicate()
	print(out.decode())
	print(err.decode(), file=sys.stderr)

def parseArguments():
	parser = argparse.ArgumentParser(prog="build_subcluster_report", description='', usage='%(prog)s [options]')
	
	input_args = parser.add_argument_group('Input')
	input_args.add_argument('-i', '--input-rds', required=True, help='Name of input RDS', metavar='', dest='input_rds')
	input_args.add_argument('-c', '--column-names', required=True, nargs='+', help='Column names', metavar='', dest='column_names')
	input_args.add_argument('-f', '--filter-values', required=True, nargs='+', help='Filter values', metavar='', dest='filter_values')
	input_args.add_argument('-m', '--norm-method', required=True, help='Normalization method', metavar='', dest='norm_method')
	input_args.add_argument('-p', '--num-pc', required=True, help='Number of PCs', metavar='', dest='num_pc')
	input_args.add_argument('-g', '--featured-genes', nargs='+', help='Featured genes', metavar='', dest='featured_genes')
	input_args.add_argument('-n', '--rerun-normalization', action='store_true', help='Rerun normalization', dest='rerun_normalization')
	input_args.add_argument('-v', '--rerun-variable-features', action='store_true', help='Rerun find variable features', dest='rerun_variable_features')
	input_args.add_argument('-s', '--rerun-scale-data', action='store_true', help='Rerun normalization', dest='rerun_scale_data')
	input_args.add_argument('-o', '--only-positive-deg', action='store_true', help='Only include positive log2FC for cluster markers', dest='only_positive_deg')

	return parser.parse_args()

if __name__ == "__main__":
	args = parseArguments()
	main(args)
