#!/usr/bin/env Rscript

library(rtracklayer)

gtf <- import("/data/work/scenic/Gallus_gallus_gca000002315v5.GRCg6a.108.chr.gtf")

anno_df <- as.data.frame(gtf)

head(anno_df)

anno_df_gene <- anno_df[anno_df$type == "gene", ]

head(anno_df_gene)

length(rownames(anno_df_gene))

write.csv(anno_df_gene, "chicken_gene_annotation.csv", row.names = FALSE)

length(rownames(anno_df))
