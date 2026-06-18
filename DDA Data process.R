library(MSstats)

parse_cli_args <- function() {
	args <- commandArgs(trailingOnly = TRUE)
	parsed <- list()
	for (a in args) {
		kv <- strsplit(a, "=", fixed = TRUE)[[1]]
		if (length(kv) >= 2) {
			key <- kv[1]
			value <- paste(kv[-1], collapse = "=")
			parsed[[key]] <- value
		}
	}
	parsed
}

as_bool <- function(x, default = FALSE) {
	if (is.null(x) || x == "") {
		return(default)
	}
	tolower(as.character(x)) %in% c("1", "true", "t", "yes", "y")
}

get_param <- function(params, key, default = NULL) {
	if (!is.null(params[[key]]) && params[[key]] != "") {
		return(params[[key]])
	}
	default
}

map_log_trans <- function(log_choice) {
	lc <- tolower(log_choice)
	if (lc %in% c("log2", "2")) {
		return(2)
	}
	if (lc %in% c("log10", "10")) {
		return(10)
	}
	if (lc %in% c("none", "false", "no")) {
		return(FALSE)
	}
	stop(paste0("Unsupported log transformation: ", log_choice))
}

map_normalization <- function(norm_choice) {
	nc <- tolower(norm_choice)
	if (nc %in% c("none", "false", "no")) {
		return(FALSE)
	}
	if (nc %in% c("equalize_medians", "equalizemedians")) {
		return("equalizeMedians")
	}
	if (nc == "quantile") {
		return("quantile")
	}
	if (nc %in% c("global_standards", "globalstandards")) {
		return("globalStandards")
	}
	stop(paste0("Unsupported normalization method: ", norm_choice))
}

map_feature_subset <- function(feature_choice) {
	fc <- tolower(feature_choice)
	if (fc == "all_features") {
		return("all")
	}
	if (fc == "top_n_features") {
		return("topN")
	}
	if (fc == "remove_uninformative_outliers") {
		return("highQuality")
	}
	stop(paste0("Unsupported feature selection: ", feature_choice))
}

filter_runs_by_missingness <- function(raw_df, threshold = 0.5) {
	run_col <- if ("Run" %in% names(raw_df)) "Run" else NULL
	intensity_col <- if ("Intensity" %in% names(raw_df)) "Intensity" else NULL
	if (is.null(run_col) || is.null(intensity_col)) {
		warning("Run/Intensity columns not found, skipping run missingness filtering.")
		return(raw_df)
	}

	run_levels <- unique(raw_df[[run_col]])
	miss_rate_by_run <- tapply(is.na(raw_df[[intensity_col]]), raw_df[[run_col]], mean)
	keep_runs <- names(miss_rate_by_run)[miss_rate_by_run <= threshold]

	filtered <- raw_df[raw_df[[run_col]] %in% keep_runs, , drop = FALSE]
	message(paste0("Run filtering: kept ", length(unique(filtered[[run_col]])), " / ", length(run_levels), " runs (threshold=", threshold, ")"))
	filtered
}

params <- parse_cli_args()

root_dir <- get_param(params, "rootDir", "")
input_file <- get_param(params, "inputFile", "msstats.csv")
log_choice <- get_param(params, "logTransform", "log10")
norm_choice <- get_param(params, "normalization", "none")
feature_choice <- get_param(params, "featureSelection", "all_features")
top_n <- as.integer(get_param(params, "topN", "20"))
imputation <- as_bool(get_param(params, "imputation", "no"), default = FALSE)
remove_high_missing <- as_bool(get_param(params, "removeHighMissingRuns", "no"), default = FALSE)
missing_threshold <- as.numeric(get_param(params, "missingRunThreshold", "0.5"))
standards_type <- get_param(params, "standardsType", "proteins")
standards_raw <- get_param(params, "standards", "")
output_file <- get_param(params, "outputFile", "Protein_level_DDA_results.csv")

input_path <- if (root_dir == "") input_file else file.path(root_dir, input_file)
if (!file.exists(input_path)) {
	stop(paste0("Input file not found: ", input_path))
}

message(paste0("Using MSstats input: ", input_path))

raw <- read.csv(input_path, na.strings = c("", "NA", "0"), check.names = FALSE, stringsAsFactors = FALSE)

if ("ProteinName" %in% names(raw)) {
	raw$ProteinName <- factor(raw$ProteinName)
}
if ("PeptideSequence" %in% names(raw)) {
	raw$PeptideSequence <- factor(raw$PeptideSequence)
}

if (remove_high_missing) {
	raw <- filter_runs_by_missingness(raw, threshold = missing_threshold)
}

if (nrow(raw) == 0) {
	stop("No rows available after preprocessing.")
}

dp_args <- list(
	raw = raw,
	logTrans = map_log_trans(log_choice),
	normalization = map_normalization(norm_choice),
	featureSubset = map_feature_subset(feature_choice),
	MBimpute = imputation
)

if (!is.na(top_n) && top_n > 0) {
	dp_args$n_top_feature <- top_n
}

if (tolower(norm_choice) %in% c("global_standards", "globalstandards")) {
	standards_vec <- c()
	if (standards_raw != "") {
		standards_vec <- strsplit(standards_raw, "\\|", perl = TRUE)[[1]]
		standards_vec <- trimws(standards_vec)
		standards_vec <- standards_vec[standards_vec != ""]
	}

	if (length(standards_vec) == 0) {
		stop("Global standards normalization selected but no standards were provided.")
	}

	dp_args$nameStandards <- standards_vec
	dp_args$which_quantification <- if (tolower(standards_type) == "peptides") "FeatureLevel" else "ProteinLevel"
}

tmp_dir <- if (root_dir == "") file.path(getwd(), "tmp") else file.path(root_dir, "tmp")
if (!dir.exists(tmp_dir)) {
	dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)
}

old_wd <- getwd()
on.exit(setwd(old_wd), add = TRUE)
setwd(tmp_dir)

message("Running MSstats::dataProcess with selected parameters...")
processed_data <- do.call(dataProcess, dp_args)
rm(raw)
invisible(gc())

prot_level_file <- processed_data$ProteinLevelData
if (is.null(prot_level_file)) {
	stop("MSstats::dataProcess did not return ProteinLevelData.")
}
rm(processed_data)
invisible(gc())

output_path <- if (root_dir == "") output_file else file.path(root_dir, output_file)
write.csv(prot_level_file, output_path, row.names = FALSE)

message(paste0("Done. Output written to: ", output_path))

