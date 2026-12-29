# run the mectx clustering WITH DEFAULTS
#
# run from this folder:
#   Rscript 2_run_mectx.R
#
# writes output/mectx_clusters.csv (each patient's cluster for k = 3 to 20, plus survival)
# and output/mectx_results.rds for the nxt step

library(mectx)

med_data <- read.csv("output/med_data.csv")
metadata <- read.csv("output/metadata.csv")

norm <- tx_normalize(med_data, metadata)   # puts each patient on a 4week timeline
res  <- tx_cluster_surv(metadata, norm)    # PCA kmeans UMAP

write.csv(res$Cluster_surv, "output/mectx_clusters.csv", row.names = FALSE)
saveRDS(list(norm = norm, res = res), "output/mectx_results.rds")
cat(nrow(res$cluster_results), "patients clustered. k = 5 sizes:", table(res$cluster_results$Cluster_k5), "\n")
