library(tidyverse)

meta_original=read.delim("metadata.txt",header=T,sep="\t")
paths=read.delim("pathways.txt",header=T,sep="\t")
taxa=read.delim("taxa.txt",header=T,sep="\t")

meta = meta_original %>%
  separate_rows(category, sep=";") %>% 
  mutate(category_binary=c(), value=1) %>% 
  pivot_wider(names_from=category,
              values_from=value,
              values_fill=list(value=0))

taxa_cols=taxa$sample.id
taxa = t(taxa[,-1])
colnames(taxa) = taxa_cols
taxa = as.data.frame(taxa)

paths_cols=sub(":.*","",paths$sample.id)
paths = t(paths[,-1])
colnames(paths) = paths_cols
paths = as.data.frame(paths)

full = cbind(meta, taxa, paths)

save(full,meta,meta_original,taxa,paths,file="train.RData")
