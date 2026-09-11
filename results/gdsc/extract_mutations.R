
library(SummarizedExperiment)
mf <- readRDS("/Volumes/tjogzt4T/data/gdsc_download/GDSC2_molecularProfiles.rds")
mut_se <- mf$mutation_exome
mat <- assays(mut_se)[[1]]
bin_mat <- matrix(0, nrow=nrow(mat), ncol=ncol(mat))
rownames(bin_mat) <- rownames(mat)
colnames(bin_mat) <- colnames(mat)
for(i in 1:nrow(mat)) {
  for(j in 1:ncol(mat)) {
    if(!is.na(mat[i,j]) && mat[i,j] != "wt" && mat[i,j] != "") {
      bin_mat[i,j] <- 1
    }
  }
}
write.csv(bin_mat, "/Volumes/thinkplus/network/subject10/data/gdsc/mutation_matrix.csv", quote=FALSE)
cat(sprintf("Mutation matrix: %d genes x %d cell lines\n", nrow(bin_mat), ncol(bin_mat)))
cat(sprintf("Total mutations: %d\n", sum(bin_mat)))
