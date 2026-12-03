#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
pileup_file <- args[1]
output_dir  <- args[2]

if (is.na(pileup_file) || is.na(output_dir)) {
    stop("Usage: Rscript pileup_analysis.R <pileup_file> <output_dir>")
}

if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

library(readr)
library(dplyr)
library(stringi)
library(tools)

###############
# 1. Read pileup
###############

message("Reading pileup file: ", pileup_file)

df <- read_delim(
    pileup_file,
    delim = "\t",
    col_names = FALSE,
    show_col_types = FALSE
)

if (ncol(df) < 5)
    stop("Input pileup does not have at least 5 columns")

df <- df[,1:5]
colnames(df)[1:3] <- c("chr","pos","ref")

sample_name <- tools::file_path_sans_ext(basename(pileup_file))
sample_name <- sub("(?i)\\.bwa$", "", sample_name, perl = TRUE)
colnames(df)[5] <- sample_name

# filter rows where 4th column > 9 (like: awk '{if ($4 > 9) print $0}')
cov4 <- suppressWarnings(as.numeric(df[[4]]))
df_filtered <- df[!is.na(cov4) & cov4 > 9, ]

merged_file <- file.path(output_dir, paste0(sample_name, "_merged_first3_plus_5th_filtered_coverage10X.txt"))
write.table(df_filtered, merged_file, sep="\t", row.names=FALSE, quote=FALSE)
message("✔ Merged file written to: ", merged_file)

#############################
# 2. Compute symbol frequencies WITHOUT unnesting
#############################

pileup_vec <- df[[sample_name]]
n <- length(pileup_vec)

message("Counting symbols for ", n, " positions…")

count_symbol <- function(vec, sym) {
    stri_count_fixed(vec, sym)
}

# non-supporting
dot  <- count_symbol(pileup_vec, ".")
comma <- count_symbol(pileup_vec, ",")

# supporting (case-insensitive)
A <- count_symbol(pileup_vec, "A") + count_symbol(pileup_vec, "a")
T <- count_symbol(pileup_vec, "T") + count_symbol(pileup_vec, "t")
C <- count_symbol(pileup_vec, "C") + count_symbol(pileup_vec, "c")
G <- count_symbol(pileup_vec, "G") + count_symbol(pileup_vec, "g")

NS <- dot + comma
S  <- A + T + C + G

pctSNP <- ifelse(NS + S > 0, (S / (NS + S)) * 100, NA)

#############################
# 3. Expanded output file
#############################

df_out <- df %>%
    mutate(
        dot = dot,
        comma = comma,
        A = A, T = T, C = C, G = G,
        NS = NS,
        S = S,
        `%SNP` = pctSNP
    )

expanded_file <- file.path(output_dir, paste0(sample_name, ".txt"))
write.table(df_out, expanded_file, sep="\t", row.names=FALSE, quote=FALSE)
message("✔ Column-expanded file written to: ", expanded_file)

#############################
# 4. Summary
#############################

summary_df <- df[,1:3]
summary_df[[sample_name]] <- pctSNP
summary_df$Average_tot <- summary_df[[sample_name]]

summary_file <- file.path(output_dir, paste0(sample_name, "_Summary.txt"))
write.table(summary_df, summary_file, sep="\t", row.names=FALSE, quote=FALSE)

#############################
# 5. Frequency bins
#############################

bins <- seq(0.1, 1, by = 0.1)
avg <- summary_df$Average_tot
avg_bins <- cut(avg, breaks=c(0, bins), include.lowest=TRUE)

freq_df <- as.data.frame(table(avg_bins))
colnames(freq_df) <- c("Bin", "Frequency")
freq_df$Total <- sum(freq_df$Frequency)
freq_df$Percent <- freq_df$Frequency / freq_df$Total * 100

freq_file <- file.path(output_dir, paste0(sample_name, "_Frequency_Average_tot.txt"))
write.table(freq_df, freq_file, sep="\t", row.names=FALSE, quote=FALSE)

message("✔ Analysis completed.")
