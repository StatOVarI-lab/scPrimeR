#' @import dplyr
#' @import tibble
#' @import ggplot2
#' @import patchwork
#' @import stringr
#' @importFrom mixsmsn smsn.mix
#' @importFrom purrr map_int
#' @importFrom stats complete.cases
#' @importFrom utils write.table


#' @title Assign barcodes to cells based on thresholds
#' @description Assigns barcodes to cells using lower and upper thresholds.
#' @param barcode_count_matrix Matrix of barcode counts (barcodes x cells)
#' @param thresh_lower Lower threshold for assignment
#' @param thresh_upper Upper threshold for assignment
#' @return Named character vector: cell -> assigned barcodes (separated by semi-colons)
.assign_barcodes <- function(barcode_count_matrix, thresh_lower, thresh_upper) {
  mat <- as.matrix(barcode_count_matrix)
  cells <- colnames(mat)
  barcodes <- rownames(mat)
  output <- vector("list", length = length(cells))
  names(output) <- cells
  for (cell in cells) {
    # Only assign if the set of barcodes above thresh_upper is the same as above thresh_lower
    if (sum(mat[, cell] > thresh_upper) == sum(mat[, cell] > thresh_lower)) {
      assigned <- barcodes[mat[, cell] > thresh_upper]
      output[[cell]] <- if (length(assigned) > 0) paste(assigned, collapse = ";") else NA_character_
    } else {
      output[[cell]] <- NA_character_
    }
  }
  return(output)
}


#' @title Fit mixture model to barcode counts
#' @description Fits a mixture model to log2 barcode counts and determines thresholds.
#' @param vals Numeric vector of barcode counts (filtered)
#' @param thresh Minimum threshold
#' @param g Number of mixture components
#' @return List with thresh_lower and thresh_upper
.fit_barcode_thresholds <- function(vals, thresh, g) {
  fit <- smsn.mix(log2(vals), nu = 0, g = g, get.init = TRUE, criteria = TRUE, group = TRUE, family = "Skew.normal", 
                  calc.im = FALSE, obs.prob = TRUE)
  ind1 <- which.min(fit$mu)
  idx_lower <- which(fit$obs.prob[, ind1] > 0.9)
  thresh_lower <- if (length(idx_lower) == 0) thresh else max(vals[max(idx_lower)], thresh, na.rm = TRUE)
  idx_upper <- which(fit$obs.prob[, ind1] < 0.1)
  thresh_upper <- if (length(idx_upper) == 0) max(vals) else min(vals[min(idx_upper)], max(vals), na.rm = TRUE)
  list(thresh_lower = thresh_lower, thresh_upper = thresh_upper, fit = fit)
}

#' @title Barcode calling with QC plots and assignment
#' @description Calls barcodes for each cell, fits thresholds, generates QC plots, and saves assignments.
#' @param barcode_matrix Matrix of barcode counts (barcodes x cells)
#' @param sample_name Name of the sample
#' @param barcode_name Name of the barcode type
#' @param thresh Minimum count threshold
#' @param g Number of mixture components
#' @param output_dir Directory to save outputs
#' @return List with thresholds, assignments, and QC plot
#' @export
barcode_calling <- function(barcode_matrix, sample_name = "", barcode_name = "gRNA", thresh = 1, g = 3, output_dir = ".") {
  if (!requireNamespace("Matrix", quietly = TRUE)) stop("Please install the 'Matrix' package for sparse matrix support.")
  if (!is.null(rownames(barcode_matrix)) && any(str_detect(rownames(barcode_matrix), ";"))) {
    stop("Error: Barcode row names must not contain semi-colons.")
  }
  if (!is.null(colnames(barcode_matrix)) && any(str_detect(colnames(barcode_matrix), ";"))) {
    stop("Error: Barcode column names must not contain semi-colons.")
  }

  is_sparse <- inherits(barcode_matrix, "sparseMatrix")
  vals <- if (is_sparse) barcode_matrix@x else as.numeric(barcode_matrix)
  vals <- vals[vals >= thresh & !is.na(vals)]
  if (length(vals) > 1000) vals <- sample(vals, 1000)
  vals <- sort(vals)

  thresholds <- .fit_barcode_thresholds(vals, thresh, g)
  thresh_lower <- thresholds$thresh_lower
  thresh_upper <- thresholds$thresh_upper
  fit <- thresholds$fit

  if (thresh_lower > thresh_upper) {
    warning("barcode_calling(): for sample '", sample_name, "' (", barcode_name,
            ", g = ", g, ", thresh = ", thresh, ") the lower threshold (", thresh_lower,
            ") is above the upper threshold (", thresh_upper, "). The mixture model has ",
            "probably mistaken barcode signal for background, and many cells may be left ",
            "unassigned. Check the QC plot and consider a lower 'thresh' or a different 'g'.",
            call. = FALSE)
  }

  # Assignment
  barcode_assignment <- .assign_barcodes(barcode_matrix, thresh_lower, thresh_upper)
  saveRDS(barcode_assignment, file = file.path(output_dir, paste0("barcode_assignment_", sample_name, ".rds")))

  # QC plots
  df_assign <- tibble(prob_cluster1 = fit$obs.prob[, which.min(fit$mu)], log_barcode_counts = log2(vals))
  df_thresh <- tibble(xintercept = c(log2(thresh_lower), log2(thresh_upper)), thresholds = c("thresh_lower", "thresh_upper"))
  p1 <- ggplot(df_assign, aes(x = .data$log_barcode_counts, y = .data$prob_cluster1)) +
    geom_point(size = 1, alpha = 0.2) +
    geom_vline(aes(xintercept = .data$xintercept, color = .data$thresholds), df_thresh, linewidth = 1, alpha = 0.7) +
    xlab("log2(Barcode UMI count)") + ylab("Probability of being in left cluster") +
    theme_classic(base_size = 14) +
    scale_color_manual(values = c("thresh_lower" = "darkblue", "thresh_upper" = "darkred")) +
    theme(legend.key = element_rect(fill = "white", colour = "black"), legend.position = "bottom") +
    ggtitle(paste0("Barcode assignment: ", sample_name))

  df_assign_2 <- tibble(log_barcode_counts = log2(vals))
  df_thresh_2 <- tibble(xintercept = c(log2(thresh_lower), log2(thresh_upper)), thresholds = c("thresh_lower", "thresh_upper"))
  p3 <- ggplot(df_assign_2, aes(x = .data$log_barcode_counts)) +
    geom_histogram(bins = 50, fill = "grey70", color = "black") +
    geom_vline(aes(xintercept = .data$xintercept, color = .data$thresholds), df_thresh_2, linewidth = 1, alpha = 0.7) +
    ylab("Cell count") + xlab("log2(Barcode UMI count)") +
    theme_classic(base_size = 14) +
    scale_color_manual(values = c("thresh_upper" = "darkred", "thresh_lower" = "darkblue")) +
    theme(legend.key = element_rect(fill = "white", colour = "black"), legend.position = "bottom") +
    ggtitle("Barcode UMI count distribution")

  nr_barcodes <- barcode_assignment %>%
    map_int(~ if (is.na(.x) || .x == "") 0 else str_count(.x, ";") + 1)
  p4 <- tibble(nr_barcodes = nr_barcodes) %>%
    ggplot(aes(x = as.factor(.data$nr_barcodes))) +
    geom_bar(fill = "steelblue") +
    theme_classic(base_size = 14) +
    xlab(paste0("Number of ", barcode_name, " per cell")) + ylab("Number of cells") +
    ggtitle("Barcode per cell distribution")

  pp <- (p1 / p3 / p4) + patchwork::plot_annotation(title = sample_name)
  pdf_file <- file.path(output_dir, paste0("barcode_QC_", sample_name, ".pdf"))
  png_file <- file.path(output_dir, paste0("barcode_QC_", sample_name, ".png"))
  ggsave(pdf_file, pp, width = 10, height = 12)
  ggsave(png_file, pp, width = 10, height = 12, dpi = 300)

  barcode_assignment[barcode_assignment == ""] <- NA_character_
  output <- list(
    thresh_lower = thresh_lower,
    thresh_upper = thresh_upper,
    barcode_assignment = tibble(cell = names(barcode_assignment), barcode = unlist(barcode_assignment)),
    QC_plot = pp
  )
  output
}


            
.run_barcode_calling_param_grid <- function(barcode_matrix, sample_name, barcode_name, param_list, output_dir) {
  results <- lapply(seq_along(param_list), function(i) {
    params <- param_list[[i]]
    result <- barcode_calling(
      barcode_matrix = barcode_matrix,
      # barcode_name keeps the puro and pegRNA output files apart
      sample_name = paste0(sample_name, "_", barcode_name, "_param", i),
      barcode_name = barcode_name,
      thresh = params$thresh,
      g = params$g,
      output_dir = output_dir
    )
    saveRDS(
      c(thresh_lower = result$thresh_lower, thresh_upper = result$thresh_upper),
      file = file.path(output_dir, paste0("barcode_thresholds_", sample_name, "_",
                                           barcode_name, "_param", i, ".rds"))
    )
    result
  })
  results
}
            
            
            
#' @title Assign missing pegs based on puro barcode and pegRNA counts
#' @param merged Data frame with columns cell, puro, peg
#' @param peg_counts Matrix of peg counts (pegs x cells)
#' @return Data frame with updated peg assignments
assign_missing_pegs <- function(merged, peg_counts) {
  no_peg_cells <- merged %>% filter(is.na(.data$peg)) %>% pull("cell")
  for (cell in no_peg_cells) {
    # Skip if cell not in peg_counts matrix
    if (!(cell %in% colnames(peg_counts))) {
      next
    }
    puro_barcode <- merged %>% filter(.data$cell == !!cell) %>% pull("puro")
    same_puro_pegs <- merged %>% filter(.data$puro == puro_barcode & !is.na(.data$peg)) %>% pull("peg")
    if (length(same_puro_pegs) > 0) {
      peg_counts_cell <- peg_counts[, cell, drop = FALSE]
      peg_max <- rownames(peg_counts_cell)[which.max(as.vector(peg_counts_cell))]
      if (peg_max %in% same_puro_pegs) {
        merged$peg[merged$cell == cell] <- peg_max
      }
    }
  }
  merged
}

#' @title Assign missing puros based on pegRNA and puro-barcode counts
#' @param merged Data frame with columns cell, puro, peg
#' @param puro_counts Matrix of puro counts (puro_barcodes x cells)
#' @return Data frame with updated puro assignments
assign_missing_puros <- function(merged, puro_counts) {
  no_puro_cells <- merged %>% filter(is.na(.data$puro)) %>% pull("cell")
  for (cell in no_puro_cells) {
    # Skip if cell not in puro_counts matrix
    if (!(cell %in% colnames(puro_counts))) {
      next
    }
    peg_barcode <- merged %>% filter(.data$cell == !!cell) %>% pull("peg")
    same_peg_puros <- merged %>% filter(.data$peg == peg_barcode & !is.na(.data$puro)) %>% pull("puro")
    if (length(same_peg_puros) > 0) {
      puro_counts_cell <- puro_counts[, cell, drop = FALSE]
      puro_max <- rownames(puro_counts_cell)[which.max(as.vector(puro_counts_cell))]
      if (puro_max %in% same_peg_puros) {
        merged$puro[merged$cell == cell] <- puro_max
      }
    }
  }
  merged
}

#' @title Assign both pegRNA and puro-barcode for cells missing both, if their max combination exists
#' already as a puro-peg combination.
#' @param merged Data frame with columns cell, puro, peg
#' @param peg_counts Matrix of peg counts (barcodes x cells)
#' @param puro_counts Matrix of puro counts (barcodes x cells)
#' @return Data frame with updated assignments
assign_missing_both <- function(merged, peg_counts, puro_counts) {
  no_peg_puro_cells <- merged %>% filter(is.na(.data$peg) & is.na(.data$puro)) %>% pull("cell")
  for (cell in no_peg_puro_cells) {
    if (!(cell %in% colnames(peg_counts)) || !(cell %in% colnames(puro_counts))) {
      next  # Skip cells not present in counts matrices
    }
    peg_counts_cell <- peg_counts[, cell, drop = FALSE]
    puro_counts_cell <- puro_counts[, cell, drop = FALSE]
    peg_max <- rownames(peg_counts_cell)[which.max(as.vector(peg_counts_cell))]
    puro_max <- rownames(puro_counts_cell)[which.max(as.vector(puro_counts_cell))]
    combo_exists <- merged %>%
      filter(.data$puro == puro_max, .data$peg == peg_max) %>%
      nrow() > 0
    if (combo_exists) {
      merged$peg[merged$cell == cell] <- peg_max
      merged$puro[merged$cell == cell] <- puro_max
    }
  }
  merged
}
            
#' @title Process and extend pegRNA/puro-barcode assignments for a sample
#' @description Merges assignments, calculates puro-barcode/pegRNA assignment stats, 
#' and extends missing assignments.
#' @param consensus_puro Data frame of consensus puro assignments
#' @param consensus_peg Data frame of consensus peg assignments
#' @param peg_counts Matrix of peg counts (barcodes x cells)
#' @param puro_counts Matrix of puro counts (barcodes x cells)
#' @param sample_id Sample name/id
#' @param output_folder Folder to save CSVs
#' @return Extended merged assignment data frame
#' @export
process_and_extend_assignments <- function(consensus_puro, consensus_peg, peg_counts, puro_counts, sample_id, output_folder) {
  merged <- full_join(
    as.data.frame(consensus_puro),
    as.data.frame(consensus_peg),
    by = "cell"
  )

  write.table(merged, paste0(output_folder, "/merged_puro_peg_assignments_", sample_id, ".csv"),
              sep = ",",col.names=TRUE,row.names=FALSE)
  merged <- assign_missing_pegs(merged, peg_counts)
  merged <- assign_missing_puros(merged, puro_counts)
  merged <- assign_missing_both(merged, peg_counts, puro_counts)
    
  merged <- merged[complete.cases(merged),]
    
  puro_stats <- merged %>%
    group_by(.data$puro) %>%
    mutate(n_cells = n()) %>%
    group_by(.data$puro, .data$peg, .data$n_cells) %>%
    summarize(n_peg = n(), .groups = "drop") %>%
    group_by(.data$puro, .data$n_cells) %>%
    mutate(prop_peg = .data$n_peg / .data$n_cells) %>%
    ungroup()

  valid_puros <- puro_stats %>%
  filter(.data$prop_peg >= 0.75) %>%
  pull("puro") %>%
  unique()
    
  merged <- merged %>%
    mutate(peg = ifelse(.data$puro %in% valid_puros, .data$peg, NA_character_))
      
  merged <- merged %>%
    mutate(puro = ifelse(.data$puro %in% valid_puros, .data$puro, NA_character_))
    
  write.table(puro_stats, paste0(output_folder, "/puro_peg_intial_assignment_stats_", sample_id, ".csv"),
              sep = ",",col.names=TRUE,row.names=FALSE)


  write.table(merged, paste0(output_folder, "/merged_puro_peg_assignments_extended_", sample_id, ".csv"),
              sep = ",",col.names=TRUE,row.names=FALSE)
  merged
}


#' @title Consensus barcode assignment across parameter grid
#' @description For each cell, returns the barcode assignment that is the most frequent 
#' across parameter sets. If there is a tie, returns NA.
#' @param calling_results List of barcode_calling results (from  .run_barcode_calling_param_grid)
#' @return Data frame with columns cell and barcode (consensus assignment)
#' @export
consensus_barcode_assignment <- function(calling_results) {
  # Extract all assignments into a data frame
  assignments <- lapply(calling_results, function(res) res$barcode_assignment)
  assignments_df <- Reduce(function(x, y) full_join(x, y, by = "cell"), assignments)
  # For each cell, find the most frequent barcode assignment
    consensus <- assignments_df %>%
      rowwise() %>%
      mutate(barcode = {
        vals <- c_across(setdiff(names(assignments_df), "cell"))
        if (length(vals) == 0) NA_character_
        else if (sum(is.na(vals)) >= length(vals)/2) NA_character_ #NA dominates
        else {
          tab <- table(vals)
          if (sum(tab == max(tab)) > 1) NA_character_ # tie
            else names(tab)[which.max(tab)]
        }
      }) %>%
      ungroup() %>%
      select("cell", "barcode")
  consensus
}
            
#' Run full puro-barcode/pegRNA assignment pipeline 
#' @param puro_matrices  List of puro-barcode umi count matrices
#' @param peg_matrices List of pegRNA umi count matrices
#' @param ids Vector of sample IDs
#' @param param_list_puro List of parameter sets for puro-barcode for the mixture model 
#' (each a list with g and thresh, see ".fit_barcode_thresholds")
#' @param param_list_peg List of parameter sets for pegRNA (each a list with g and thresh, 
#' see ".fit_barcode_thresholds")
#' @param output_dir Directory to save results and figures
#' @return Saves barcode assignments, QC plots and the
#'   final assignment tables (\code{merged_puro_peg_assignments_extended_<id>.csv})
#'   and per-parameter threshold RDS files are written to \code{output_dir}.
#'   Returns NULL.
#' @export
run_full_barcode_assignment_pipeline <- function(
    puro_matrices,
    peg_matrices,
    ids,
    param_list_puro,
    param_list_peg,
    output_dir
) {
 
  # Run barcode calling for each parameter set
 puro_calling_results <- lapply(seq_along(ids), function(j) {
    results <- .run_barcode_calling_param_grid(
    puro_matrices[[j]],
    sample_name = ids[j],
    barcode_name = "puro",
    param_list = param_list_puro,
    output_dir = output_dir
  )})
 
  consensus_assignments_puro <- lapply(puro_calling_results, consensus_barcode_assignment)
  names(consensus_assignments_puro) <- ids
 # saveRDS(consensus_assignments_puro, file = file.path(output_dir, "puro_assignment_consensus.rds"))
  
  peg_calling_results <- lapply(seq_along(ids), function(j) {
    .run_barcode_calling_param_grid(
      peg_matrices[[j]],
      sample_name = ids[j],
      barcode_name = "peg",
      param_list = param_list_peg,
      output_dir = output_dir
    )
  })
   
  consensus_assignments_peg <- lapply(peg_calling_results, consensus_barcode_assignment)
  names(consensus_assignments_peg) <- ids
 # saveRDS(consensus_assignments_peg, file = file.path(output_dir, 
      #               "peg_assignment_consensus.rds"))
  
 for (j in seq_along(ids)) {
  puro_df <- consensus_assignments_puro[[j]]
  peg_df <- consensus_assignments_peg[[j]]
  merged <- dplyr::full_join(
    puro_df %>% rename(puro = "barcode"),
    peg_df %>% rename(peg = "barcode"),
    by = "cell"
  )
  n_puro <- ifelse(is.na(merged$puro) | merged$puro == "", 0, stringr::str_count(merged$puro, ";") + 1)
  n_peg <- ifelse(is.na(merged$peg) | merged$peg == "", 0, stringr::str_count(merged$peg, ";") + 1)
  
  keep <- (n_puro == 1 & n_peg == 0) | (n_puro == n_peg) | (n_peg == 1 & n_puro == 0)
     
  merged <- merged[keep,]

  puro_stats <- merged %>%
    group_by(.data$puro) %>%
    mutate(n_cells = n()) %>%
    group_by(.data$puro, .data$peg, .data$n_cells) %>%
    summarize(n_peg = n(), .groups = "drop") %>%
    group_by(.data$puro, .data$n_cells) %>%
    mutate(prop_peg = .data$n_peg / .data$n_cells) %>%
    filter(.data$prop_peg >= 0.7) %>%
    filter(.data$n_peg == max(.data$n_peg)) %>%
    ungroup()
  valid_puros <- puro_stats$puro
     
  merged <- merged %>% filter(.data$puro %in% valid_puros)

  process_and_extend_assignments(
    merged %>% select("cell", "puro"),
    merged %>% select("cell", "peg"),
    peg_matrices[[j]],
    puro_matrices[[j]],
    ids[j],
    output_dir
  )
}
  

}
