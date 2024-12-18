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
	output.append(clustering())
	output.append(session_info())
	write_output(output)
	run_markdown()

def print_header(args):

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
	  batch_value: "{}"
	  column_name: "{}"
	  group_name: "{}"
	  norm_method: "{}"
	  npcs: {}
	---
	''').format(args.input_rds, args.batch_value, args.column_name, args.filter_value, args.norm_method, args.num_pc).strip())

def print_libraries():
	
	return(dedent(
	'''
	```{r, load_libraries, message=FALSE, include=FALSE}
	suppressPackageStartupMessages({
	  library(Seurat)
	  library(dplyr)
	  library(harmony)
	  library(clustree)
	})
	```'''))

def load_data():
	
	return(dedent(
	'''
	```{r load_data, warning=FALSE}
	Data = readRDS(params$input_rds)
	selected_cells=rownames(Data@meta.data[Data@meta.data[,params$column_name]==params$group_name,])
	Data=subset(Data,cells=selected_cells)
	metadata_reduced = Data@meta.data %>% select(-starts_with("RNA_snn_res"), -seurat_clusters)
	Data@meta.data = metadata_reduced
	```'''))

def process_data():
	
	return(dedent(
	'''
	```{r process_data, error=FALSE,warning=FALSE,message=FALSE,echo=FALSE}
	DefaultAssay(Data)="RNA"
	
	if (length(unique(Data[[params$batch_value]]))==1) {
	
	  if (params$norm_method=="SCT") {
	    Data=SCTransform(Data)
	  } else {
	    Data=NormalizeData(Data,normalization.method=params$norm_method)
	    Data=FindVariableFeatures(Data)
	    Data=ScaleData(Data)
	  }
	  
	  Data=RunPCA(Data,npcs=100)
	
	  ElbowpotData=data.frame(stdev=Data@reductions[["pca"]]@stdev,PCs=seq(1,length(Data@reductions[["pca"]]@stdev)))
	  
	  pc.changes=diff(diff(smooth(Data@reductions[["pca"]]@stdev)))
	  pc.changes=abs(pc.changes)
	  pc.changes=which(pc.changes>=mean(pc.changes))
	  
	  Data=RunTSNE(Data,dims = 1:(max(pc.changes)+2), reduction = "pca")
	  Data=RunUMAP(Data,dims = 1:(max(pc.changes)+2), reduction = "pca")
	  
	  Data=FindNeighbors(Data,dims = 1:(max(pc.changes)+2), reduction ="pca")
	  
	} else {
	  Data=SplitObject(Data,split.by = params$batch_value)
	  Data.fixed=list()
	  for (i in 1:length(names(Data))) {
	    temp=Data[[names(Data)[i]]]
	    DefaultAssay(temp)="RNA"
	    if (params$norm_method=="SCT") {
	      temp=SCTransform(temp)
	    } else {
	      temp=NormalizeData(temp,normalization.method=params$norm_method)
	      temp=FindVariableFeatures(temp)
	    }
	    Data.fixed[[i]]=temp
	  }
	  rm(temp)
	
	  Data.varfea=SelectIntegrationFeatures(Data.fixed)
	
	  Data <- merge(Data[[1]],Data[-1])
	 
	  if (params$norm_method=="SCT") {
	    DefaultAssay(Data)=	"SCT"
	  }
	  
	  VariableFeatures(Data) = Data.varfea
	   
	  if ("percent.mt"%in%colnames(Data@meta.data)) {
	    Data <- ScaleData(Data,vars.to.regress="percent.mt")
	  } else {
	    Data <- ScaleData(Data)
	  }
	  
	  Data=RunPCA(Data,npcs=100)
	
	  Data=RunHarmony(Data,assay.use = DefaultAssay(Data), group.by.vars = "sample",max.iter.harmony = 10000, max.iter.cluster = 10000)
	
	  ElbowpotData=data.frame(stdev=Data@reductions[[ifelse("harmony"%in%names(Data@reductions),yes="harmony",no="pca")]]@stdev,PCs=seq(1,length(Data@reductions[[ifelse("harmony"%in%names(Data@reductions),yes="harmony",no="pca")]]@stdev)))
	
	  pc.changes=diff(diff(smooth(Data@reductions$harmony@stdev)))
	  pc.changes=abs(pc.changes)
	  pc.changes=which(pc.changes>=mean(pc.changes))
	
	  Data=RunTSNE(Data,dims = 1:ifelse(params$npcs==0,yes=max(pc.changes)+1,no=params$npcs), reduction = ifelse("harmony"%in%names(Data@reductions), yes="harmony",no="pca"))
	  Data=RunUMAP(Data,dims = 1:ifelse(params$npcs==0,yes=max(pc.changes)+1,no=params$npcs), reduction = ifelse("harmony"%in%names(Data@reductions), yes="harmony", no="pca"))
	  Data=FindNeighbors(Data,dims = 1:(max(pc.changes)+2), reduction = ifelse("harmony"%in%names(Data@reductions), yes="harmony", no="pca"))
	}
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
	  DimPlot(Data,reduction = "tsne",group.by="sample")+NoLegend()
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
	  DimPlot(Data,reduction = "umap",group.by="sample")+NoLegend()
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

def clustering():
	
	return(dedent(
	'''
	# Clustering Visualization {.tabset .tabset-pills}
	
	```{r clustering, results=FALSE}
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
	
	## tSNE
	
	```{r tSNE_color_by_cluster}
	if (length(unique(Data$sample))==1){
	  DimPlot(Data,reduction = "tsne")
	} else {
	  DimPlot(Data,reduction = "tsne",split.by="sample",ncol=2)
	}
	```
	
	## UMAP
	
	```{r UMAP_color_by_cluster}
	if (length(unique(Data$sample))==1){
	  DimPlot(Data,reduction = "umap")
	} else {
	  DimPlot(Data,reduction = "umap",split.by="sample",ncol=2)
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
	input_args.add_argument('-b', '--batch-value', required=True, help='Batch value', metavar='', dest='batch_value')
	input_args.add_argument('-c', '--column-name', required=True, help='Column name', metavar='', dest='column_name')
	input_args.add_argument('-f', '--filter-value', required=True, help='Filter value', metavar='', dest='filter_value')
	input_args.add_argument('-n', '--norm-method', required=True, help='Normalization method', metavar='', dest='norm_method')
	input_args.add_argument('-p', '--num-pc', required=True, help='Number of PCs', metavar='', dest='num_pc')
	return parser.parse_args()

if __name__ == "__main__":
	args = parseArguments()
	main(args)