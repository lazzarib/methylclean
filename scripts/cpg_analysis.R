#!/usr/bin/env Rscript

# ================================================================
# CpG ANALYSIS WITH STRICT <= 1.0% SNP FILTER (RAM & DISK OPTIMIZED)
# ================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})

# ----------------------------------------------------------------
# 1. CLI ARGUMENTS & PATH RESOLUTION
# ----------------------------------------------------------------
# Usage:
#   Rscript cpg_analysis.R [summary_dir_or_results_dir] [output_dir] [temp_dir] [target_chr] [max_snp]

args <- commandArgs(trailingOnly = TRUE)

find_default_r_analysis_dir <- function() {
  if (dir.exists("r_analysis") && length(list.files("r_analysis", pattern = "_Summary\\.txt$")) > 0) {
    return(normalizePath("r_analysis", mustWork = FALSE))
  }
  result_dirs <- Sys.glob(c("results", "results_*"))
  result_dirs <- result_dirs[dir.exists(result_dirs)]
  for (rd in sort(result_dirs)) {
    cand <- file.path(rd, "r_analysis")
    if (dir.exists(cand) && length(list.files(cand, pattern = "_Summary\\.txt$")) > 0) {
      return(normalizePath(cand, mustWork = FALSE))
    }
  }
  return(normalizePath(".", mustWork = FALSE))
}

resolve_input_dir <- function(arg_path) {
  if (is.null(arg_path) || arg_path == "") {
    return(find_default_r_analysis_dir())
  }
  p <- normalizePath(arg_path, mustWork = FALSE)
  if (basename(p) != "r_analysis" && dir.exists(file.path(p, "r_analysis"))) {
    return(file.path(p, "r_analysis"))
  }
  return(p)
}

input_dir         <- resolve_input_dir(if (length(args) >= 1) args[1] else "")
output_dir        <- if (length(args) >= 2 && args[2] != "") normalizePath(args[2], mustWork = FALSE) else file.path(input_dir, "OUTPUT_CpG_STRICT_1PERCENT")
temp_dir          <- if (length(args) >= 3 && args[3] != "") normalizePath(args[3], mustWork = FALSE) else file.path(output_dir, "TEMP_FILES")
TARGET_CHR        <- if (length(args) >= 4 && args[4] != "") args[4] else "1"
MAX_SNP_THRESHOLD <- if (length(args) >= 5 && args[5] != "") as.numeric(args[5]) else 1.0
EXCLUDE_BREEDS    <- NULL

if (!dir.exists(input_dir)) {
  stop("Input directory does not exist: ", input_dir)
}
if (!dir.exists(temp_dir))   dir.create(temp_dir, recursive = TRUE)
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

extract_sample_name <- function(path) {
  bn <- basename(path)
  if (grepl("_Summary\\.txt$", bn)) {
    return(sub("_Summary\\.txt$", "", bn))
  }
  name <- sub("^Summary_", "", bn)
  sub("\\.[^.]+$", "", name)
}

# ----------------------------------------------------------------
# 2. DISCOVER SUMMARY FILES (*_Summary.txt)
# ----------------------------------------------------------------
summary_files <- sort(list.files(
  path = input_dir,
  pattern = "_Summary\\.txt$",
  full.names = TRUE
))

if (length(summary_files) == 0) {
  summary_files <- sort(list.files(
    path = input_dir,
    pattern = "^Summary_.*\\.txt$",
    full.names = TRUE
  ))
}

if (length(summary_files) == 0) {
  stop("No *_Summary.txt files found in: ", input_dir)
}

cat(sprintf("Reading summary files from: %s\n", input_dir))
cat(sprintf("Found %d Summary files. Starting low-memory CpG processing...\n\n", length(summary_files)))

# ----------------------------------------------------------------
# 2A. VISUAL / DIAGNOSTIC CHECK ON FIRST SAMPLE
# ----------------------------------------------------------------
first_file  <- summary_files[1]
breed_first <- extract_sample_name(first_file)

dt_check <- fread(
  first_file,
  select = c("chr", "pos", "ref", "Average_tot"),
  colClasses = list(character = c("chr", "ref"), numeric = c("pos", "Average_tot"))
)
dt_check[, ref := toupper(ref)]
setkey(dt_check, chr, pos)

chr_data <- dt_check[chr == TARGET_CHR]
if (nrow(chr_data) == 0) {
  chr_data <- dt_check[seq_len(min(10000L, nrow(dt_check)))]
}

chr_data[, `:=`(
  ref_minus1 = shift(ref, n = 1, type = "lag"),
  pos_minus1 = shift(pos, n = 1, type = "lag"),
  avg_minus1 = shift(Average_tot, n = 1, type = "lag"),
  ref_plus1  = shift(ref, n = 1, type = "lead"),
  pos_plus1  = shift(pos, n = 1, type = "lead"),
  avg_plus1  = shift(Average_tot, n = 1, type = "lead")
), by = chr]

chr_data[, `:=`(
  has_left  = !is.na(pos_minus1) & (pos_minus1 == pos - 1),
  has_right = !is.na(pos_plus1)  & (pos_plus1  == pos + 1),
  is_C      = (ref == "C")
)]
chr_data[, `:=`(
  is_CpG_fwd = (is_C & has_right & !is.na(ref_plus1)  & ref_plus1  == "G"),
  is_CpG_rev = (is_C & has_left  & !is.na(ref_minus1) & ref_minus1 == "G")
)]
chr_data[, is_CpG := (is_CpG_fwd | is_CpG_rev)]

chr_data[, `:=`(
  C_valid        = (!is.na(Average_tot) & Average_tot >= 0),
  G_plus1_valid  = (!is.na(avg_plus1)   & avg_plus1   >= 0),
  G_minus1_valid = (!is.na(avg_minus1)  & avg_minus1  >= 0)
)]

chr_data[, evaluable := (
  is_CpG & C_valid & ((is_CpG_fwd & G_plus1_valid) | (is_CpG_rev & G_minus1_valid))
)]
chr_data[, `:=`(
  C_pass_1perc  = (!is.na(Average_tot) & Average_tot <= MAX_SNP_THRESHOLD),
  G_plus1_pass  = (!is.na(avg_plus1)   & avg_plus1   <= MAX_SNP_THRESHOLD),
  G_minus1_pass = (!is.na(avg_minus1)  & avg_minus1  <= MAX_SNP_THRESHOLD)
)]
chr_data[, PASSA_FILTRO_FINALE := (
  evaluable & C_pass_1perc & ((is_CpG_fwd & G_plus1_pass) | (is_CpG_rev & G_minus1_pass))
)]

visual_control <- chr_data[, .(
  Breed      = breed_first,
  chr        = chr,
  pos_BEB    = pos,
  ref_BEB    = ref,
  avg_BEB    = Average_tot,
  pos_minus1 = ifelse(has_left,  pos_minus1, NA_real_),
  ref_minus1 = ifelse(has_left,  ref_minus1, NA_character_),
  avg_minus1 = ifelse(has_left,  avg_minus1, NA_real_),
  pos_plus1  = ifelse(has_right, pos_plus1,  NA_real_),
  ref_plus1  = ifelse(has_right, ref_plus1,  NA_character_),
  avg_plus1  = ifelse(has_right, avg_plus1,  NA_real_),
  is_CpG     = is_CpG,
  evaluable  = evaluable,
  PASSA_FILTRO_FINALE = PASSA_FILTRO_FINALE
)]

file_visual_out <- file.path(output_dir, paste0("0_Visual_Control_Chr_", TARGET_CHR, "_Raw.txt"))
fwrite(visual_control, file_visual_out, sep = "\t", quote = FALSE, na = "NA")
rm(dt_check, chr_data, visual_control)
gc(verbose = FALSE)

# ----------------------------------------------------------------
# 3. PER-SAMPLE LOOP WITH INTERMEDIATE DISK STORAGE (.rds)
# ----------------------------------------------------------------
counts_list         <- vector("list", length(summary_files))
temp_files_filtered <- character(length(summary_files))

for (i in seq_along(summary_files)) {
  file_curr  <- summary_files[i]
  breed_name <- extract_sample_name(file_curr)

  cat(sprintf("[%d/%d] Processing & saving temp to disk: %s ...\n", i, length(summary_files), breed_name))

  dt <- fread(
    file_curr,
    select = c("chr", "pos", "ref", "Average_tot"),
    colClasses = list(character = c("chr", "ref"), numeric = c("pos", "Average_tot"))
  )

  dt[, ref := toupper(ref)]
  setkey(dt, chr, pos)

  dt[, `:=`(
    is_C       = (ref == "C"),
    ref_plus1  = shift(ref, n = 1, type = "lead"),
    pos_plus1  = shift(pos, n = 1, type = "lead"),
    avg_plus1  = shift(Average_tot, n = 1, type = "lead"),
    ref_minus1 = shift(ref, n = 1, type = "lag"),
    pos_minus1 = shift(pos, n = 1, type = "lag"),
    avg_minus1 = shift(Average_tot, n = 1, type = "lag")
  ), by = chr]

  dt[, `:=`(
    has_right = !is.na(pos_plus1)  & (pos_plus1  == pos + 1),
    has_left  = !is.na(pos_minus1) & (pos_minus1 == pos - 1)
  )]

  c_sites <- dt[is_C == TRUE]
  c_sites[, `:=`(
    is_CpG_fwd = (has_right & !is.na(ref_plus1)  & ref_plus1  == "G"),
    is_CpG_rev = (has_left  & !is.na(ref_minus1) & ref_minus1 == "G")
  )]
  c_sites[, is_CpG := (is_CpG_fwd | is_CpG_rev)]

  c_sites[, `:=`(
    C_valid        = (!is.na(Average_tot) & Average_tot >= 0),
    G_plus1_valid  = (!is.na(avg_plus1)   & avg_plus1   >= 0),
    G_minus1_valid = (!is.na(avg_minus1)  & avg_minus1  >= 0)
  )]

  c_sites[, evaluable := (
    is_CpG & C_valid & ((is_CpG_fwd & G_plus1_valid) | (is_CpG_rev & G_minus1_valid))
  )]

  valid_cpgs <- c_sites[evaluable == TRUE]
  valid_cpgs[, `:=`(
    C_pass_1perc = (!is.na(Average_tot) & Average_tot <= MAX_SNP_THRESHOLD),
    G_pass_1perc = ifelse(
      is_CpG_fwd,
      (!is.na(avg_plus1)  & avg_plus1  <= MAX_SNP_THRESHOLD),
      (!is.na(avg_minus1) & avg_minus1 <= MAX_SNP_THRESHOLD)
    )
  )]
  valid_cpgs[, is_good_CpG := (C_pass_1perc & G_pass_1perc)]

  total_eval <- nrow(valid_cpgs)
  good_eval  <- sum(valid_cpgs$is_good_CpG, na.rm = TRUE)
  counts_list[[i]] <- data.frame(
    Breed                = breed_name,
    Total_Evaluable_CpG  = total_eval,
    Valid_CpG_Sites_1pct = good_eval,
    Valid_CpG_Pct        = if (total_eval > 0) round((good_eval / total_eval) * 100, 2) else 0,
    stringsAsFactors     = FALSE
  )

  filtered_dt <- valid_cpgs[is_good_CpG == TRUE, .(
    Probe      = paste0("Chr", chr, ":", pos, "-", pos),
    Chromosome = chr,
    Start      = pos,
    val_minus1 = ifelse(has_left,  avg_minus1,  NA_real_),
    val_BEB    = Average_tot,
    val_plus1  = ifelse(has_right, avg_plus1,   NA_real_)
  )]

  setnames(
    filtered_dt,
    old = c("val_minus1", "val_BEB", "val_plus1"),
    new = c(paste0(breed_name, "_-1"), paste0(breed_name, "_BEB"), paste0(breed_name, "_+1"))
  )

  tmp_file <- file.path(temp_dir, sprintf("filt_%04d_%s.rds", i, breed_name))
  saveRDS(filtered_dt, tmp_file)
  temp_files_filtered[i] <- tmp_file

  rm(dt, c_sites, valid_cpgs, filtered_dt)
  gc(verbose = FALSE)
}

# ----------------------------------------------------------------
# 4. INTERSECT & MERGE COMMON CpG PROBES INTO WIDE MATRIX
# ----------------------------------------------------------------
cat("\nIdentifying CpG probes shared across all samples...\n")

probe_sets    <- lapply(temp_files_filtered, function(f) readRDS(f)$Probe)
common_probes <- Reduce(intersect, probe_sets)
cat(sprintf("Found %d common CpG probes across all samples.\n", length(common_probes)))

first_dt   <- readRDS(temp_files_filtered[1])
final_wide <- first_dt[Probe %in% common_probes]
setkey(final_wide, Probe)

if (length(temp_files_filtered) > 1) {
  for (f in temp_files_filtered[-1]) {
    dt_full  <- readRDS(f)
    val_cols <- colnames(dt_full)[4:6]
    dt_curr  <- dt_full[Probe %in% common_probes, c("Probe", val_cols), with = FALSE]
    setkey(dt_curr, Probe)
    final_wide <- dt_curr[final_wide]
    setkey(final_wide, Probe)
    rm(dt_full, dt_curr)
    gc(verbose = FALSE)
  }
}

breeds_all    <- vapply(summary_files, extract_sample_name, character(1))
target_breeds <- if (is.null(EXCLUDE_BREEDS)) breeds_all else setdiff(breeds_all, EXCLUDE_BREEDS)

cols_minus1 <- paste0(target_breeds, "_-1")
cols_beb    <- paste0(target_breeds, "_BEB")
cols_plus1  <- paste0(target_breeds, "_+1")

ordered_cols <- intersect(
  c("Probe", "Chromosome", "Start", cols_minus1, cols_beb, cols_plus1),
  colnames(final_wide)
)
final_wide <- final_wide[, ..ordered_cols]

# ----------------------------------------------------------------
# 5. WRITE FINAL OUTPUTS & CLEAN TEMP FILES
# ----------------------------------------------------------------
file_counts_out   <- file.path(output_dir, "1_Summary_Counts_CpG_1percent.txt")
file_filtered_out <- file.path(output_dir, "3_FILTERED_CpG_Average_tot_WIDE_1percent.txt")
file_common_out   <- file.path(output_dir, "4_Common_CpG_Probes_List_1percent.txt")
file_for_cov_out  <- file.path(output_dir, "ordered_output_chr_start.txt")

counts_summary <- bind_rows(counts_list)
write.table(counts_summary, file_counts_out, sep = "\t", quote = FALSE, row.names = FALSE)

cat("Writing wide matrix to disk...\n")
fwrite(final_wide, file_filtered_out, sep = "\t", quote = FALSE, na = "NA")

common_probes_dt <- final_wide[, .(Probe, Chromosome, Start)]
fwrite(common_probes_dt, file_common_out, sep = "\t", quote = FALSE)

unlink(temp_dir, recursive = TRUE)

risultato <- final_wide[, .(
  chr   = as.character(Chromosome),
  start = as.numeric(Start)
)]
risultato <- risultato[!is.na(chr) & chr != "" & !is.na(start)]
risultato[, chr_num := suppressWarnings(as.numeric(chr))]
setorder(risultato, chr_num, chr, start, na.last = TRUE)
risultato[, chr_num := NULL]

fwrite(risultato, file_for_cov_out, sep = "\t", quote = FALSE)
cat(sprintf("Saved sorted coordinates: %s (%d rows)\n", file_for_cov_out, nrow(risultato)))

cat("\n============================================================\n")
cat("CPG ANALYSIS COMPLETED SUCCESSFULLY\n")
cat("============================================================\n")
cat(sprintf("Output directory: %s\n", output_dir))
cat(sprintf("WIDE file: %s (%d rows x %d cols)\n", basename(file_filtered_out), nrow(final_wide), ncol(final_wide)))
print(counts_summary)

