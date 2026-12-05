#' @title MA.plot
#'
#' @description Plots a MA plot log2(basemean) x log2(FoldChange) of differential expression results
#'
#' @param DEprot.analyses.object An object of class \code{DEprot.analyses}.
#' @param contrast Number indicating the position of the contrast to use for the plotting.
#' @param up.color String indicating the color to use for up-regulated proteins in the plots. Default: \code{"indianred"}.
#' @param down.color String indicating the color to use for up-regulated proteins in the plots. Default: \code{"steelblue"}.
#' @param density.colors List of colors, passed to \code{scale_fill_gradientn}, to use for the density gradient. Default: \code{"colorRampPalette(colors = RColorBrewer::brewer.pal(9, "Blues"))(101)"}.
#' @param point.size Numeric value indicating the size of the dots. Default: \code{2}.
#' @param point.alpha Numeric value between 0 and 1 to indicate the transparency (alpha) of the dots. Default: \code{0.5}.
#' @param title String indicating the title to use. Default: \code{NULL} (automatic title).
#' @param use.uncorrected.pvalue Logical value indicating whether it should be used the normal p-value instead of the adjusted one (differential proteins numbers are recomputed). Default: \code{FALSE}, padj is used.
#' @param symmetric.y Logical values indicating whether the y-axis scale should be symmetric or not. Default: \code{TRUE}.
#' @param dot.labels String vector indicating labels to show on the plot that should correspond to \code{prot.id} column values. Default: \code{NULL} (no labels shown).
#' @param label.top.n Single integer value (or \code{NULL}) indicating the number of top differentially expressed proteins to label automatically. Differential proteins (up- or down-regulated) are ranked by \code{-log10(padj) * abs(log2FC)} and the top \code{N} are labeled; if fewer than \code{N} differential proteins are available, all of them are labeled. When \code{use.uncorrected.pvalue = TRUE}, the uncorrected p-value is used in the ranking instead of the adjusted one. Any IDs provided through \code{dot.labels} are added to the automatically selected ones, and \code{labels.in.boxes} together with the other label aesthetics apply to them as well. Default: \code{NULL} (no automatic labels).
#' @param protein.names.pattern Character indicating a regular expression to remove from the protein IDs. Default: \code{""}, no alterations in the protein IDs.
#' @param labels.in.boxes Logical value indicating whether the labels should be visualized as boxes. Default: \code{FALSE}.
#' @param label.font.size Numeric value indicating the size to use for the dot labels. Default: \code{2}.
#' @param label.max.overlaps Numeric value indicating the maximum number of overlaps allowed between labels. Default: \code{100}.
#' @param min.segment.length.labels Numeric value indicating the minimal length of the segments that connect the labels to the points. Default: \code{0} (segment always shown).
#'
#' @return A ggplot object.
#'
#' @name MA.plot
#'
#' @import dplyr
#' @import ggplot2
#' @importFrom purrr pmap
#' @importFrom RColorBrewer brewer.pal
#' @import ggtext
#' @import ggrepel
#' @importFrom grDevices colorRampPalette
#'
#' @author Sebastian Gregoricchio
#'
#' @examples
#' MA.plot(DEprot.analyses.object = DEprot::test.toolbox$diff.exp.limma,
#'         contrast = 1) +
#'   ggplot2::ylab("log<sub>2</sub>(Fold Change FBS/6h.DMSO)")
#'
#' \donttest{
#' MA.plot(DEprot.analyses.object = DEprot::test.toolbox$diff.exp.limma,
#'         contrast = 1,
#'         label.top.n = 10) +
#'   ggplot2::ylab("log<sub>2</sub>(Fold Change FBS/6h.DMSO)")
#' }
#'
#'
#' @export MA.plot

MA.plot =
  function(DEprot.analyses.object,
           contrast = 1,
           up.color = "indianred",
           down.color = "steelblue",
           density.colors = colorRampPalette(colors = RColorBrewer::brewer.pal(9, "Blues"))(101),
           point.size = 2,
           point.alpha = 0.5,
           title = NULL,
           use.uncorrected.pvalue = FALSE,
           symmetric.y = TRUE,
           dot.labels = NULL,
           protein.names.pattern = "",
           labels.in.boxes = FALSE,
           label.font.size = 2,
           label.max.overlaps = 100,
           min.segment.length.labels = 0,
           label.top.n = NULL) {

    # ### Libraries
    # require(dplyr)
    # require(ggplot2)


    ### check label.top.n
    if (!is.null(label.top.n)) {
      if (!is.numeric(label.top.n) || length(label.top.n) != 1 || is.na(label.top.n) || label.top.n < 0) {
        stop("'label.top.n' must be a single non-negative integer or NULL.")
      }
      label.top.n = floor(label.top.n)
    }


    ### check object
    if (!(methods::is(DEprot.analyses.object, "DEprot.analyses"))) {
      stop("The input must be an object of class 'DEprot.analyses'.")
    }

    ### check and collect contrast
    if (is.numeric(contrast)) {
      if (contrast <= length(DEprot.analyses.object@analyses.result.list)) {
        data = DEprot.analyses.object@analyses.result.list[[contrast]]$results
        n.diff = DEprot.analyses.object@analyses.result.list[[contrast]]$n.diff
        contrasts.info = DEprot.analyses.object@contrasts[[contrast]]

        # Change the column for 'FDR' column into 'padj' for prolfqua analyses
        if ("strategy" %in% names(DEprot.analyses.object@differential.analyses.params)) {
          data = data %>% dplyr::rename(padj = FDR)
        }

      } else {
        stop("The 'contrast' indicated is not available.")
      }
    } else {
      stop("The 'contrast' must be a numeric value.")
    }


    ## Define params and counts
    colors.plots = c(up.color, down.color)
    names(colors.plots) = c(contrasts.info$var.1, contrasts.info$var.2)


    ### Make a table for plotting
    diff.tb = data.frame(prot.id = data$prot.id,
                         log2.Fold_group1.vs.group2 = data[,5],
                         padj = data$padj,
                         basemean.log2 = data$basemean.log2,
                         diff.status = factor(data$diff.status, levels = names(colors.plots)))



    ### Define pvalue
    if (use.uncorrected.pvalue == TRUE) {
      diff.tb$padj = data$p.value

      de.status =
        function(FC, p) {
          ifelse(p < DEprot.analyses.object@differential.analyses.params$padj.th,
                 yes = ifelse(abs(FC) >= log2(DEprot.analyses.object@differential.analyses.params$linear.FC.th),
                              yes = ifelse(sign(FC) == 1,
                                           yes = contrasts.info$var.1,
                                           no = contrasts.info$var.2),
                              no = "null"),
                 no = ifelse(FC >= log2(DEprot.analyses.object@differential.analyses.params$linear.FC.unresp.range[1]) & FC <= log2(DEprot.analyses.object@differential.analyses.params$linear.FC.unresp.range[2]),
                             yes = "unresponsive",
                             no = "null"))
        }

      diff.tb$diff.status =
        factor(unlist(purrr::pmap(.l = list(FC = diff.tb$log2.Fold_group1.vs.group2,
                                            p = diff.tb$padj),
                                  .f = function(FC,p){de.status(FC,p)})),
               levels = c(names(colors.plots), "unresponsive", "null"))

      n.diff =
        data.frame(diff.tb %>%
                     dplyr::group_by(diff.status, .drop = FALSE) %>%
                     dplyr::summarise(n = n(),
                                      median.FoldChange = median(log2.Fold_group1.vs.group2)))
    }



    ### Make MA-plot
    ma.plot =
      ggplot() +
      stat_density_2d(data = diff.tb,
                      aes(x = basemean.log2,
                          y = log2.Fold_group1.vs.group2,
                          fill = after_stat(count)),
                      geom = "raster",
                      contour = FALSE,
                      show.legend = TRUE,
                      n = 200,
                      adjust = 5) +
      scale_fill_gradientn(colours = density.colors, name = "Count")


    if (sum((n.diff %>% dplyr::filter(!(diff.status %in% c("unresponsive", "null"))))$n, na.rm = TRUE) > 0) {
      ma.plot =
        ma.plot +
        geom_point(data = dplyr::filter(diff.tb, diff.status %in% c(contrasts.info$var.1,contrasts.info$var.2)),
                   mapping = aes(x = basemean.log2,
                                 y = log2.Fold_group1.vs.group2,
                                 color = diff.status),
                   alpha = point.alpha,
                   size = point.size,
                   stroke = NA,
                   show.legend = TRUE,
                   inherit.aes = FALSE) +
        scale_color_manual(values = colors.plots, name = "Differential\nstatus", drop = FALSE)
    }

    ma.plot =
      ma.plot +
      geom_hline(yintercept = c(-1,1)*log2(DEprot.analyses.object@differential.analyses.params$linear.FC.th), linetype = 2, color = "gray40") +
      geom_hline(yintercept = 0, linetype = 1, color = "steelblue") +
      theme_classic() +
      xlab("log<sub>2</sub>(Base Mean)") +
      ylab(paste0("log<sub>2</sub>(Fold Change<sub>",contrasts.info$var.1,"</sup>/<sub>",contrasts.info$var.2,"</sub></sub>)")) +
      ggtitle(ifelse(is.null(title), yes = paste0("**",contrasts.info$var.1, "** *vs* **", contrasts.info$var.2, "**"), no = title)) +
      scale_x_continuous(expand = c(0,0)) +
      annotate(geom = "text",
               x = -Inf, y = -Inf,
               color = colors.plots[2],
               hjust = -0.2, vjust = -0.5,
               label = paste0("n = ",n.diff[n.diff$diff.status == contrasts.info$var.2,"n"])) +
      annotate(geom = "text",
               x = -Inf, y = +Inf,
               hjust = -0.2, vjust = 1.5,
               color = colors.plots[1],
               label = paste0("n = ",n.diff[n.diff$diff.status == contrasts.info$var.1,"n"])) +
      theme(axis.ticks = element_line(color = "black"),
            axis.text = element_text(color = "black"),
            axis.title.x = ggtext::element_markdown(color = "black"),
            axis.title.y = ggtext::element_markdown(color = "black"),
            plot.title = ggtext::element_markdown(color = "black", hjust = 0.5),
            aspect.ratio = 0.6)


    # add labels if required
    ## Collect the protein IDs to label: top-N differentially expressed + user-provided (dot.labels)
    labels.to.show = dot.labels

    if (!is.null(label.top.n)) {
      if (label.top.n >= 1) {
        # keep only differentially expressed proteins (up- or down-regulated) and rank them
        top.diff.tb =
          diff.tb %>%
          dplyr::filter(diff.status %in% c(contrasts.info$var.1, contrasts.info$var.2)) %>%
          dplyr::mutate(ranking.score = -log10(padj) * abs(log2.Fold_group1.vs.group2)) %>%
          dplyr::filter(!is.na(ranking.score)) %>%
          dplyr::arrange(dplyr::desc(ranking.score))

        # take the top N (or all available differential proteins if fewer than N)
        if (nrow(top.diff.tb) > 0) {
          labels.to.show = c(labels.to.show,
                             top.diff.tb$prot.id[1:min(label.top.n, nrow(top.diff.tb))])
        }
      }
    }

    labels.to.show = unique(labels.to.show)


    if (!is.null(labels.to.show)) {
      filt.tb = dplyr::filter(.data = diff.tb, prot.id %in% labels.to.show)

      if (nrow(filt.tb) > 0) {
        if (labels.in.boxes == TRUE) {
          ma.plot =
            ma.plot +
            ggrepel::geom_label_repel(data = filt.tb,
                                      aes(x = basemean.log2,
                                          y = log2.Fold_group1.vs.group2,
                                          label = gsub(protein.names.pattern,"",prot.id)),
                                      color = "black",
                                      show.legend = FALSE,
                                      min.segment.length = min.segment.length.labels,
                                      max.overlaps = label.max.overlaps,
                                      size = label.font.size)
        } else {
          ma.plot =
            ma.plot +
            ggrepel::geom_text_repel(data = filt.tb,
                                     aes(x = basemean.log2,
                                         y = log2.Fold_group1.vs.group2,
                                         label = gsub(protein.names.pattern,"",prot.id)),
                                     color = "black",
                                     show.legend = FALSE,
                                     min.segment.length = min.segment.length.labels,
                                     max.overlaps = label.max.overlaps,
                                     size = label.font.size)
        }
      }
    }


    if (symmetric.y == TRUE) {
      y.max = max(abs(ggplot_build(ma.plot)$layout$panel_params[[1]]$y.range))
      ma.plot = ma.plot + scale_y_continuous(expand = c(0,0), limits = c(-1,1)*y.max)
    }

    ### Export plot
    return(ma.plot)
  } # END of function
