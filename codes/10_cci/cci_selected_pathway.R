# Full-score export from the pooled, batch-specific CellChat fit. The original
# EC-contrast annotations are preserved for compatibility. Manuscript figures
# apply their own selection to all raw rows, not the exploratory selected list.
write_cci_screen <- function(object, outdir, ec=c("EC_i","EC_o"), mg=c("M0","M1","M2"),
                             p_cutoff=0.01, fold_cutoff=2, min_mg=2L) {
  stopifnot(
    length(ec) == 2L,
    length(mg) > 0L,
    !anyDuplicated(c(ec, mg)),
    !anyNA(c(ec, mg)),
    p_cutoff > 0, p_cutoff < 1,
    fold_cutoff > 1,
    min_mg >= 1, min_mg <= length(mg),
    min_mg == as.integer(min_mg)
  )

  groups <- c(ec, mg)
  prob <- object@net$prob
  pval <- object@net$pval

  if (length(dim(prob)) != 3L || length(dim(pval)) != 3L) {
    stop("Use one fitted, unmerged CellChat object with net$prob and net$pval.")
  }

  invalid_axes <- function(a) {
    d <- dimnames(a)
    length(d) != 3L || !is.numeric(a) ||
      any(vapply(d, function(x) !length(x) || anyNA(x) ||
                   any(!nzchar(x)) || anyDuplicated(x) > 0L, logical(1)))
  }
  if (invalid_axes(prob) || invalid_axes(pval)) {
    stop("Probability and p-value arrays must have unique names on all three axes.")
  }

  if (!setequal(groups, dimnames(prob)[[1]]) ||
      !setequal(groups, dimnames(prob)[[2]])) {
    stop("Group names do not match the network. Check levels(object@idents).")
  }

  n_cells <- table(object@idents)
  if (anyNA(n_cells[groups]) || any(n_cells[groups] == 0)) {
    stop("Every requested group must contain cells.")
  }

  lr_ids <- dimnames(prob)[[3]]
  if (!length(lr_ids)) {
    stop("No ligand-receptor interactions in the fitted object.")
  }

  if (!setequal(groups, dimnames(pval)[[1]]) ||
      !setequal(groups, dimnames(pval)[[2]]) ||
      !setequal(lr_ids, dimnames(pval)[[3]])) {
    stop("Probability and p-value array names do not match.")
  }

  prob <- prob[groups, groups, lr_ids, drop = FALSE]
  pval <- pval[groups, groups, lr_ids, drop = FALSE]

  if (any(prob < 0, na.rm = TRUE) || any(is.infinite(prob)) ||
      any(pval < 0 | pval > 1, na.rm = TRUE)) {
    stop("Invalid communication probability or p-value.")
  }

  # Match annotations by interaction ID.
  ann <- data.frame(
    interaction_name = lr_ids,
    pathway_name = NA_character_,
    interaction_name_2 = NA_character_,
    stringsAsFactors = FALSE
  )

  for (tab in list(object@LR$LRsig, object@DB$interaction)) {
    if (is.null(tab) || !nrow(tab)) next

    tab <- as.data.frame(tab, stringsAsFactors = FALSE)
    hit <- match(lr_ids, rownames(tab))

    if ("interaction_name" %in% names(tab)) {
      by_name <- match(lr_ids, as.character(tab$interaction_name))
      hit[!is.na(by_name)] <- by_name[!is.na(by_name)]
    }

    for (field in c("pathway_name", "interaction_name_2")) {
      if (!field %in% names(tab)) next

      values <- as.character(tab[[field]][hit])
      take <- (is.na(ann[[field]]) | ann[[field]] == "") &
        !is.na(values) & nzchar(values)
      ann[[field]][take] <- values[take]
    }
  }

  if (anyNA(ann$pathway_name) || any(!nzchar(ann$pathway_name))) {
    stop("Some tested LR IDs cannot be mapped to pathways in this object's database.")
  }

  no_label <- is.na(ann$interaction_name_2) |
    !nzchar(ann$interaction_name_2)
  ann$interaction_name_2[no_label] <- ann$interaction_name[no_label]

  # Use the output directory directly.
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

  if (!dir.exists(outdir)) {
    stop("Cannot create: ", outdir)
  }

  write_csv <- function(x, name) {
    utils::write.csv(x, file.path(outdir, name), row.names = FALSE)
  }

  write_csv(
    data.frame(group = groups, n_cells = as.integer(n_cells[groups])),
    "group_sizes.csv"
  )

  # Compare EC_i and EC_o separately within each MG subtype.
  screen_direction <- function(direction) {

    rows <- lapply(mg, function(m) {

      if (direction == "EC_to_MG") {
        pi <- prob[ec[1], m, ]
        po <- prob[ec[2], m, ]
        qi <- pval[ec[1], m, ]
        qo <- pval[ec[2], m, ]
      } else {
        pi <- prob[m, ec[1], ]
        po <- prob[m, ec[2], ]
        qi <- pval[m, ec[1], ]
        qo <- pval[m, ec[2], ]
      }

      d <- ann
      d$MG <- m
      d$prob_EC_i <- as.numeric(pi)
      d$prob_EC_o <- as.numeric(po)
      d$p_EC_i <- as.numeric(qi)
      d$p_EC_o <- as.numeric(qo)

      d$comparable <- is.finite(pi) & is.finite(po) &
        is.finite(qi) & is.finite(qo)

      d$sig_EC_i <- is.finite(pi) & is.finite(qi) &
        pi > 0 & qi < p_cutoff

      d$sig_EC_o <- is.finite(po) & is.finite(qo) &
        po > 0 & qo < p_cutoff

      d$prob_ratio_o_over_i <- po / pi
      d$prob_ratio_o_over_i[
        is.nan(d$prob_ratio_o_over_i)
      ] <- NA_real_

      d$pattern <- ifelse(
        d$comparable,
        "no_screening_difference",
        "not_comparable"
      )

      d$pattern[
        d$comparable & d$sig_EC_i & !d$sig_EC_o
      ] <- "EC_i_only_detected"

      d$pattern[
        d$comparable & !d$sig_EC_i & d$sig_EC_o
      ] <- "EC_o_only_detected"

      both <- d$comparable & d$sig_EC_i & d$sig_EC_o

      d$pattern[
        which(both & pi >= fold_cutoff * po)
      ] <- "both_detected_EC_i_higher"

      d$pattern[
        which(both & po >= fold_cutoff * pi)
      ] <- "both_detected_EC_o_higher"

      d$support_i <- d$pattern %in% c(
        "EC_i_only_detected",
        "both_detected_EC_i_higher"
      )

      d$support_o <- d$pattern %in% c(
        "EC_o_only_detected",
        "both_detected_EC_o_higher"
      )

      d$direction <- direction
      d
    })

    details <- do.call(rbind, rows)

    sums <- stats::aggregate(
      cbind(support_i, support_o) ~ interaction_name,
      data = details,
      FUN = sum
    )

    lr <- ann[
      match(sums$interaction_name, ann$interaction_name),
      , drop = FALSE
    ]

    lr$n_MG_support_i <- sums$support_i
    lr$n_MG_support_o <- sums$support_o

    lr$selected <- pmax(
      lr$n_MG_support_i,
      lr$n_MG_support_o
    ) >= min_mg

    lr <- lr[
      order(
        lr$pathway_name,
        -pmax(lr$n_MG_support_i, lr$n_MG_support_o),
        lr$interaction_name
      ),
      , drop = FALSE
    ]

    selected <- lr[lr$selected, , drop = FALSE]

    details$LR_selected <- details$interaction_name %in%
      selected$interaction_name

    path_summary <- data.frame(
      pathway_name = character(),
      n_selected_LR = integer()
    )

    if (nrow(selected)) {
      path_summary <- stats::aggregate(
        interaction_name ~ pathway_name,
        data = selected,
        FUN = length
      )
      names(path_summary)[2] <- "n_selected_LR"
      path_summary$pathway_name <- as.character(
        path_summary$pathway_name
      )
    }

    write_csv(details, paste0(direction, "_all_pair_scores.csv"))
    write_csv(lr, paste0(direction, "_LR_screening.csv"))
    write_csv(path_summary, paste0(direction, "_selected_pathways.csv"))

    message(
      direction, ": ", nrow(selected),
      " selected LR pairs in ", nrow(path_summary), " pathways."
    )

    list(details = details, lr = selected, pathways = path_summary)
  }

  screens <- list(
    EC_to_MG = screen_direction("EC_to_MG"),
    MG_to_EC = screen_direction("MG_to_EC")
  )

  cfg <- list(
    ec = ec,
    mg = mg,
    p_cutoff = p_cutoff,
    fold_cutoff = fold_cutoff,
    min_mg = min_mg,
    analysis_version = 6L,
    pooled_conditions = TRUE,
    CellChat_version = as.character(utils::packageVersion("CellChat"))
  )

  saveRDS(
    list(settings = cfg, screens = screens),
    file.path(outdir, "screening_results.rds")
  )

  capture.output(
    utils::sessionInfo(),
    file = file.path(outdir, "sessionInfo.txt")
  )

  invisible(list(settings=cfg, screens=screens))
}
