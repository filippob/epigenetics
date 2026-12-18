
## INSTALLING METHYLKIT
# library("devtools")
# install_github("al2na/methylKit", build_vignettes=FALSE, 
#                repos=BiocManager::repositories(),
#                dependencies=TRUE)

# BiocManager::install("methylKit")

### LOAD LIBRARIES
library("ggplot2")
library("reshape2")
library("methylKit")
library("data.table")

basefolder = "/home/filippo/Documents/epigenetics/algerian_sheep/"
data_folder = "data"
path = file.path(basefolder, data_folder)

## parameters
min_count = 20
max_coverage = 99.9
min_samples = 2 ## min. n. of samples with reads per site (e.g. a site is retained if it has reads in at least 2 samples; defaults to all samples)
groups = rep(0, length(files))

## file list
files <- list.files(
  path = path,
  pattern = "\\.bismark.cov.gz$",
  full.names = TRUE
)

writeLines(" - files to read:")
print(files)

writeLines(" - sample IDs")
sample_ids <- sub("\\.bismark.cov.gz$", "", basename(files))
i = 1
for (s in sample_ids) {
  
  print(paste(i, ") ", s))
  i = i + 1
}

writeLines(" - reading per-sample RRBS methylation data")
meth <- methRead(
  location = as.list(files),
  sample.id = as.list(sample_ids),
  assembly = "myGenome",
  treatment = groups,
  context = "CpG",
  pipeline = "bismarkCoverage"
)

n_before <- sapply(
  meth,
  function(x) nrow(getData(x))
)

gc()

writeLines(" - filtering site data")
meth_filtered <- filterByCoverage(
  meth,
  lo.count = min_count,
  hi.perc = max_coverage
)

n_after_filter <- sapply(
  meth_filtered,
  function(x) nrow(getData(x))
)

df <- data.frame(
  sample = getSampleID(meth),
  before = n_before,
  after = n_after_filter,
  retained_pct = 100 * n_after_filter / n_before
)

print("overview of n. of sites before and after filtering")
print(df)

meth_united <- unite(
  meth_filtered,
  destrand = FALSE,
  min.per.group = as.integer(min_samples) ## min. n. of samples with reads per site (default: all samples)
)

## methylation percentages
writeLines(" - percentage methylation per sample after merging")
meth_percent <- percMethylation(meth_united)

df <- as.data.frame(meth_percent)
df <- melt(df)

p <- ggplot(df, aes(x = value)) + geom_histogram(aes(fill=variable)) + facet_wrap(~variable) + guides(fill="none")

fname = file.path(basefolder, "methylation_pct.png")
ggsave(filename = fname, plot = p, device = "png")

print("% of missing covered sites per sample (after merging)")
temp <- colSums(is.na(meth_percent))/nrow(meth_percent)*100
print(temp)

########################
## METHYLATION MATRIX
########################
writeLines(" - obtaining methylation matrix")
coords <- getData(meth_united)[, c("chr", "start", "end")]

meth_matrix <- cbind(
  coords,
  as.data.frame(meth_percent)
)

colnames(meth_matrix)[-(1:3)] <- getSampleID(meth_united)

paste("N. of sites in merge methylation matrix:", nrow(meth_matrix))

fname = file.path(basefolder, "methylation_matrix.csv")
fwrite(x = meth_matrix, file = fname, sep = "\t")

print("DONE!")
