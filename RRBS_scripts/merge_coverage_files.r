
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

## file list
files <- list.files(
  path = path,
  pattern = "\\.bismark.cov.gz$",
  full.names = TRUE
)

writeLines(" - files to read:")
print(files)

## parameters
writeLines(" - setting parameters")
dss_output = TRUE ## should the output for DSS be produced? (DSS: R library for differntial analysis for count-based sequencing data)
min_count = 20
max_coverage = 99.9
min_samples = 2 ## min. n. of samples with reads per site (e.g. a site is retained if it has reads in at least 2 samples; defaults to all samples)
groups = rep(0, length(files))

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
df <- reshape2::melt(df)

p <- ggplot(df, aes(x = value)) + geom_histogram(aes(fill=variable)) + facet_wrap(~variable) + guides(fill="none")

fname = file.path(basefolder, "methylation_pct.png")
ggsave(filename = fname, plot = p, device = "png")

print("% of missing covered sites per sample (after merging)")
temp <- colSums(is.na(meth_percent))/nrow(meth_percent)*100
print(temp)

##########
### Extract data (for both % matrix and meth counts)
dat <- getData(meth_united)
coords <- dat[, c("chr", "start", "end")]
sample_ids <- getSampleID(meth_united)
pct_samples = min_samples/length(sample_ids) ## % samples with non-missing methylation data (per site)
##########

#################################
## METHYLATED/UNMETHYLATED COUNTS
#################################

###########
## The code below is if you want to start from the output of
## methylKit::unite()

# # Methylated counts
# meth_counts <- as.matrix(
#   dat[, grep("^numCs[0-9]+$", colnames(dat))]
# )
# 
# # Unmethylated counts
# unmeth_counts <- as.matrix(
#   dat[, grep("^numTs[0-9]+$", colnames(dat))]
# )
# 
# # Total coverage
# coverage_counts <- meth_counts + unmeth_counts
# 
# colnames(meth_counts) <- sample_ids
# colnames(unmeth_counts) <- sample_ids
# colnames(coverage_counts) <- sample_ids
# 
# coords <- dat[, c("chr", "start", "end")]

###########

if(dss_output) {
  
  writeLines(" - producing count data for DSS")
  print("NAs (missing data) are removed separately per sample")
  count_tables <- lapply(seq_along(meth_filtered), function(i) {
    
    dt <- as.data.table(getData(meth_filtered[[i]]))
    
    dt <- dt[, .(
      chr, start, end,
      meth = numCs,
      unmeth = numTs
    )]
    
    setnames(
      dt,
      c("meth", "unmeth"),
      paste0(c("meth_", "unmeth_"), sample_ids[i])
    )
    
    dt
  })
  
  counts <- Reduce(
    function(x, y) merge(
      x, y,
      by = c("chr", "start", "end"),
      all = TRUE
    ),
    count_tables
  )
  
  meth_cols <- paste0("meth_", sample_ids)
  
  counts <- counts[
    rowMeans(!is.na(counts[, ..meth_cols])) >= pct_samples
  ]
  
  meth_counts <- as.matrix(
    counts[, paste0("meth_", sample_ids), with = FALSE]
  )
  
  unmeth_counts <- as.matrix(
    counts[, paste0("unmeth_", sample_ids), with = FALSE]
  )
  
  colnames(meth_counts) <- sample_ids
  colnames(unmeth_counts) <- sample_ids
  
  coverage_counts <- meth_counts + unmeth_counts
  
  coords <- counts[, .(chr, start, end)]
  sample_ids <- colnames(meth_counts)
  
  dss_input <- lapply(seq_along(sample_ids), function(i) {
    
    data.frame(
      chr = as.character(coords$chr),
      pos = coords$start,
      N = coverage_counts[, i],
      X = meth_counts[, i]
    ) |>
      na.omit()
  })
  
  names(dss_input) <- sample_ids
  
  paste("N. of sites in joint count data:", nrow(counts))
  
  fname = file.path(basefolder, "DSS_counts.RData")
  save(dss_input, file = fname)
}


########################
## METHYLATION MATRIX
########################
writeLines(" - obtaining methylation matrix")
meth_matrix <- cbind(
  coords,
  as.data.frame(meth_percent)
)

colnames(meth_matrix)[-(1:3)] <- sample_ids

paste("N. of sites in merged methylation matrix:", nrow(meth_matrix))

fname = file.path(basefolder, "methylation_matrix.csv")
fwrite(x = meth_matrix, file = fname, sep = "\t")


print("DONE!")
