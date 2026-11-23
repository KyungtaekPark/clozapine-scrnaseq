# Exploratory EC_i / EC_o screening with separate bubble and chord plots.
# Run the complete script with an existing fitted object named cellchat.
# This does not rerun CellChat or perform a between-state significance test.

plot_selected <- function(
    object, ec = c("EC_i", "EC_o"), mg = c("M0", "M0/1", "M0/2", "M1"),
    outdir = "plots/cci/selected_pathways", p_cutoff = 0.01,
    fold_cutoff = 2, min_mg = 2L,
    chord_scope = c("full_pathway", "selected_direction"), dpi = 300) {

  chord_scope <- match.arg(chord_scope)

  needed <- c("CellChat", "ggplot2", "circlize")
  missing <- needed[
    !vapply(needed, requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing)) {
    stop("Missing packages: ", paste(missing, collapse = ", "))
  }

  stopifnot(
    length(ec) == 2L,
    length(mg) > 0L,
    !anyDuplicated(c(ec, mg)),
    !anyNA(c(ec, mg)),
    p_cutoff > 0, p_cutoff < 1,
    fold_cutoff > 1,
    min_mg >= 1, min_mg <= length(mg),
    min_mg == as.integer(min_mg),
    is.finite(dpi), dpi > 0
  )

  groups <- c(ec, mg)
  prob <- object@net$prob
  pval <- object@net$pval

  if (length(dim(prob)) != 3L || length(dim(pval)) != 3L) {
    stop("Use one fitted, unmerged CellChat object with net$prob and net$pval.")
  }

  if (any(vapply(dimnames(prob), is.null, logical(1))) ||
      any(vapply(dimnames(pval), is.null, logical(1))) ||
      any(vapply(dimnames(prob), anyDuplicated, integer(1)) > 0L) ||
      any(vapply(dimnames(pval), anyDuplicated, integer(1)) > 0L)) {
    stop("Probability and p-value arrays must have unique names on all three axes.")
  }

  if (!all(groups %in% dimnames(prob)[[1]]) ||
      !all(groups %in% dimnames(prob)[[2]])) {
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

  if (!all(groups %in% dimnames(pval)[[1]]) ||
      !all(groups %in% dimnames(pval)[[2]]) ||
      !all(lr_ids %in% dimnames(pval)[[3]])) {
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

  safe_name <- function(x) gsub("[^A-Za-z0-9_.-]", "_", x)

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
    chord_scope = chord_scope,
    dpi = dpi,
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

  writeLines(
    c(
      "Exploratory EC-state screening; this is not a differential significance test.",
      paste0("EC_i columns refer to ", ec[1], "; EC_o columns refer to ", ec[2], "."),
      paste0("Detection: raw probability > 0 and CellChat p-value < ", p_cutoff, "."),
      paste0("Screen: one state detected, or both detected and raw probability ratio >= ", fold_cutoff, "."),
      paste0("Keep an LR if the same EC state is supported in >= ", min_mg, " distinct MG subtypes."),
      "A pathway is selected when at least one LR passes this screen; not all its LR pairs must differ.",
      "One-sided detection does not prove absence of communication in the other state.",
      "Missing/NA estimates are not treated as zero or used for selection.",
      "Bubbles show significant points for selected LR pairs, including both EC states where detected.",
      "Bubble colours use raw probabilities and a common numerical scale across both directions.",
      "A blank bubble position means the displayed detection threshold was not met or the estimate was unavailable.",
      paste0("Chord scope: ", chord_scope, "."),
      "full_pathway: sum all p-filtered LR scores in the pathway among the requested groups.",
      "selected_direction: sum only selected LR scores and retain only the corresponding EC-to-MG or MG-to-EC edges.",
      "Chord ribbons are communication scores, not EC-state differences or between-state p-values.",
      "Chord widths are relative within each diagram and should not be compared across pathways.",
      "Only separate bubble and chord files are generated; no combined figure is created.",
      "No inference of Clozapine versus Control differences is performed here."
    ),
    file.path(outdir, "analysis_notes.txt")
  )

  # Prepare bubble-plot data.
  make_long <- function(direction) {
    s <- screens[[direction]]
    d <- s$details[s$details$LR_selected, , drop = FALSE]

    do.call(rbind, lapply(seq_along(ec), function(j) {
      z <- d[
        , c("interaction_name", "interaction_name_2", "pathway_name", "MG"),
        drop = FALSE
      ]

      z$EC <- rep(ec[j], nrow(z))
      z$prob <- if (j == 1) d$prob_EC_i else d$prob_EC_o
      z$pval <- if (j == 1) d$p_EC_i else d$p_EC_o

      z$source <- if (direction == "EC_to_MG") z$EC else z$MG
      z$target <- if (direction == "EC_to_MG") z$MG else z$EC
      z$pair <- paste(z$source, z$target, sep = " -> ")
      z
    }))
  }

  bubble_data <- lapply(names(screens), make_long)
  names(bubble_data) <- names(screens)

  for (direction in names(screens)) {
    write_csv(
      bubble_data[[direction]],
      paste0(direction, "_selected_bubble_data.csv")
    )
  }

  all_scores <- unlist(lapply(bubble_data, function(d) {
    d$prob[
      is.finite(d$prob) & is.finite(d$pval) &
        d$prob > 0 & d$pval < p_cutoff
    ]
  }))

  colour_max <- if (length(all_scores)) max(all_scores) else 1

  colours <- c(
    "#5e4fa2", "#3288bd", "#66c2a5", "#e6f598",
    "#fee08b", "#f46d43", "#9e0142"
  )

  blank_plot <- function(title, label) {
    ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0, y = 0, label = label, size = 4) +
      ggplot2::theme_void() +
      ggplot2::ggtitle(title)
  }

  bubble <- function(direction, paths) {

    title <- if (direction == "EC_to_MG") "EC to MG" else "MG to EC"
    s <- screens[[direction]]
    ids <- s$lr$interaction_name[s$lr$pathway_name %in% paths]

    if (!length(ids)) {
      return(blank_plot(
        title,
        "No pathways passed the screening criteria"
      ))
    }

    d <- bubble_data[[direction]]
    d <- d[
      d$interaction_name %in% ids &
        is.finite(d$prob) & is.finite(d$pval) &
        d$prob > 0 & d$pval < p_cutoff,
      , drop = FALSE
    ]

    d$interaction_name <- factor(d$interaction_name, levels = rev(ids))
    d$pathway_name <- factor(d$pathway_name, levels = paths)

    x_order <- if (direction == "EC_to_MG") {
      unlist(
        lapply(ec, function(e) paste(e, mg, sep = " -> ")),
        use.names = FALSE
      )
    } else {
      unlist(
        lapply(mg, function(m) paste(m, ec, sep = " -> ")),
        use.names = FALSE
      )
    }

    p_label <- paste0("p < ", format(p_cutoff, scientific = FALSE))
    d$significance <- rep(p_label, nrow(d))
    labels <- stats::setNames(
      ann$interaction_name_2,
      ann$interaction_name
    )

    ggplot2::ggplot(
      d,
      ggplot2::aes(
        x = pair, y = interaction_name,
        colour = prob, size = significance
      )
    ) +
      ggplot2::geom_point() +
      ggplot2::facet_grid(
        pathway_name ~ .,
        scales = "free_y",
        space = "free_y"
      ) +
      ggplot2::scale_x_discrete(limits = x_order, drop = FALSE) +
      ggplot2::scale_y_discrete(labels = labels) +
      ggplot2::scale_colour_gradientn(
        colours = colours,
        limits = c(0, colour_max),
        name = "Commun. Prob."
      ) +
      ggplot2::scale_size_manual(
        values = stats::setNames(3, p_label),
        name = "p-value"
      ) +
      ggplot2::guides(
        size = ggplot2::guide_legend(
          order = 1,
          override.aes = list(colour = "black")
        ),
        colour = ggplot2::guide_colourbar(order = 2)
      ) +
      ggplot2::labs(x = NULL, y = NULL, title = title) +
      ggplot2::theme_bw(base_size = 10) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(
          angle = 90, hjust = 1, vjust = 0.5
        ),
        axis.text.y = ggplot2::element_text(colour = "black"),
        panel.grid.minor = ggplot2::element_blank(),
        panel.grid.major = ggplot2::element_line(colour = "grey93"),
        strip.background = ggplot2::element_blank(),
        strip.text.y = ggplot2::element_text(angle = -90),
        panel.spacing.y = grid::unit(0.3, "lines")
      )
  }

  bubble_height <- function(direction, paths) {
    n <- sum(screens[[direction]]$lr$pathway_name %in% paths)
    max(3.3, 2.1 + 0.26 * n + 0.15 * length(paths))
  }

  save_bubble <- function(p, stem, h) {
    ggplot2::ggsave(
      file.path(outdir, paste0(stem, ".png")),
      plot = p, width = 8, height = h,
      units = "in", dpi = dpi, bg = "white",
      limitsize = FALSE
    )

    ggplot2::ggsave(
      file.path(outdir, paste0(stem, ".pdf")),
      plot = p, width = 8, height = h,
      units = "in", bg = "white",
      limitsize = FALSE, useDingbats = FALSE
    )
  }

  paths_ec_mg <- screens$EC_to_MG$pathways$pathway_name
  paths_mg_ec <- screens$MG_to_EC$pathways$pathway_name

  p_ec_mg <- bubble("EC_to_MG", paths_ec_mg)
  p_mg_ec <- bubble("MG_to_EC", paths_mg_ec)

  save_bubble(
    p_ec_mg, "EC_to_MG_bubble",
    bubble_height("EC_to_MG", paths_ec_mg)
  )

  save_bubble(
    p_mg_ec, "MG_to_EC_bubble",
    bubble_height("MG_to_EC", paths_mg_ec)
  )

  # Save a separate chord diagram for each selected pathway.
  group_colours <- stats::setNames(
    grDevices::colorRampPalette(
      c("#ff0000", "#00a9e0", "#00c843", "#a643a6")
    )(length(mg)),
    mg
  )

  group_colours <- c(
    stats::setNames(c("#ff9900", "#ff66b4"), ec),
    group_colours
  )

  with_device <- function(path, width, height, draw) {
    if (grepl("\\.png$", path)) {
      grDevices::png(
        path, width = width, height = height,
        units = "in", res = dpi, bg = "white"
      )
    } else {
      grDevices::pdf(
        path, width = width, height = height,
        useDingbats = FALSE
      )
    }

    on.exit(grDevices::dev.off(), add = TRUE)
    draw()
  }

  chord_matrix <- function(direction, pathway) {
    ids <- if (chord_scope == "full_pathway") {
      ann$interaction_name[ann$pathway_name == pathway]
    } else {
      screens[[direction]]$lr$interaction_name[
        screens[[direction]]$lr$pathway_name == pathway
      ]
    }

    z <- prob[, , ids, drop = FALSE]
    q <- pval[, , ids, drop = FALSE]

    z[!is.finite(z) | !is.finite(q) | q >= p_cutoff] <- 0
    mat <- apply(z, c(1, 2), sum)

    if (chord_scope == "selected_direction") {
      mask <- matrix(
        FALSE, length(groups), length(groups),
        dimnames = list(groups, groups)
      )

      if (direction == "EC_to_MG") {
        mask[ec, mg] <- TRUE
      } else {
        mask[mg, ec] <- TRUE
      }

      mat[!mask] <- 0
    }

    mat
  }

  chord_files <- list(
    EC_to_MG = character(),
    MG_to_EC = character()
  )

  for (direction in names(screens)) {
    paths <- screens[[direction]]$pathways$pathway_name

    for (j in seq_along(paths)) {
      path <- paths[j]
      mat <- chord_matrix(direction, path)

      stem <- paste0(
        direction, "_chord_", sprintf("%02d", j),
        "_", safe_name(path)
      )

      utils::write.csv(
        mat,
        file.path(outdir, paste0(stem, "_network.csv"))
      )

      draw <- function() {
        circlize::circos.clear()
        on.exit(circlize::circos.clear(), add = TRUE)

        graphics::par(mar = c(1, 1, 3, 1), xpd = TRUE)

        CellChat::netVisual_chord_cell(
          object,
          net = mat,
          color.use = group_colours,
          cell.order = groups,
          lab.cex = 0.9,
          scale = FALSE,
          title.name = paste(path, "signaling pathway network"),
          show.legend = FALSE
        )
      }

      png_path <- file.path(outdir, paste0(stem, ".png"))

      with_device(png_path, 6, 6, draw)
      with_device(
        file.path(outdir, paste0(stem, ".pdf")),
        6, 6, draw
      )

      chord_files[[direction]][path] <- png_path
    }
  }

  message(
    "Figures and screening tables written to: ",
    normalizePath(outdir)
  )

  invisible(list(
    outdir = outdir,
    settings = cfg,
    screens = screens,
    EC_to_MG_plot = p_ec_mg,
    MG_to_EC_plot = p_mg_ec,
    chord_files = chord_files
  ))
}

