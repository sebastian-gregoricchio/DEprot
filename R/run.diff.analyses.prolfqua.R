#' @title run.diff.analyses.prolfqua
#'
#' @description Allows for the computation of differential analyses using \href{https://pubs.acs.org/doi/10.1021/acs.jproteome.2c00441}{\code{prolfqua}} (J Proteome Research, 2023). Includes means, Fold Changes, and p-values. The package \code{prolfqua} is not installed together with \code{DEprot}: it can be installed from Bioconductor with \code{BiocManager::install("prolfqua")}.
#'
#' @param DEprot.object An object of class \code{DEprot}.
#' @param contrast.list List of 3-elements vectors indicating (in order): metadata_column, variable_1, variable_2.
#' @param replicate.column String indicating the name of a column from the metadata table in which are stored the replicate IDs. This column is required only by the strategies that include the replicate in the model (\code{"lmer"}). Default: \code{NULL}.
#' @param linear.FC.th Number indicating the (absolute) fold change threshold (linear scale) to use to define differential proteins. Default: \code{2}.
#' @param linear.FC.unresp.range A numeric 2-elements vector indicating the range (linear scale) used to define the unresponsive fold changes. Default: \code{c(1/1.1, 1.1)}.
#' @param FDR.th Numeric value indicating the FDR threshold to apply to the differential analyses. Default: \code{0.05}.
#' @param strategy String indicating the method that prolfqua should use to fit the model. One among: "lm" (linear model, default), "lmer" (linear mixed-effects model), "rlm" (robust lm). Default: \code{"lm"} (linear model).
#' @param moderate.variance String indicating whether the variance should be moderated in the evaluation of the contrast. Default: \code{FALSE}.
#' @param robust.scaling Logical value indicating whether the robust scaling of \code{prolfqua} (median centering and MAD scaling of each sample) should be applied to the intensities before the fit. Default: \code{TRUE}.
#' @param up.color String indicating the color to use for up-regulated proteins in the plots. Default: \code{"indianred"}.
#' @param down.color String indicating the color to use for up-regulated proteins in the plots. Default: \code{"steelblue"}.
#' @param unresponsive.color String indicating the color to use for unresponsive proteins in the plots. Default: \code{"purple"}.
#' @param null.color String indicating the color to use for null proteins in the plots. Default: \code{"gray"}.
#' @param which.data String indicating which type of counts should be used. One among: 'raw', 'normalized', 'norm', 'randomized', 'random', 'imputed', 'imp'. Default: \code{"imputed"}.
#' @param overwrite.analyses Logical value to indicate whether overwrite analyses already generated. Default: \code{FALSE}.
#'
#' @details The \code{results} table reports, for each group, the standard deviation (\code{sd.<group>}) and the standard
#' error of the mean (\code{sem.<group>}) of the log2 expression values, together with \code{lfcSE}, the standard error of
#' the log2(FoldChange). When \code{moderate.variance = FALSE}, \code{lfcSE} is the standard error of the contrast estimate
#' computed by \code{prolfqua}; when \code{moderate.variance = TRUE} it is the moderated standard error, consistent with the
#' moderated t-statistic reported in the \code{statistic} column. In both cases
#' \code{statistic = log2(FoldChange) / lfcSE}. Note that, when imputed counts are used, the imputation compresses the
#' variance and \code{sd}, \code{sem} and \code{lfcSE} are consequently under-estimated.
#'
#' Before fitting the model, \code{prolfqua} re-normalizes the intensities of each sample: the median of the sample is
#' subtracted and the values are divided by the median absolute deviation (MAD) of the sample, expressed relatively to the
#' average MAD of the samples. The dispersion of the samples is equalized in this way, but the log2(FoldChange) is
#' estimated on this rescaled space while \code{basemean.log2}, \code{log2.mean.<group>}, \code{sd.<group>} and
#' \code{sem.<group>} are computed directly on the counts stored in the object: the difference between the two group means
#' is therefore close to the reported fold change, without coinciding with it exactly. On counts that have already been
#' normalized within \emph{DEprot} this is a second normalization that has not been asked for, and it can be skipped with
#' \code{robust.scaling = FALSE}. The effect is stronger on imputed counts, since the imputation shrinks the MAD of a
#' sample proportionally to the number of values that were replaced, which makes the rescaling follow the pattern of the
#' missing values.
#'
#' The counts are handed to \code{prolfqua} directly in log2 scale and flagged as already transformed, so that the model is
#' fitted on the same values that are stored in the object. Firth's bias-reduced logistic regression
#' (\code{prolfqua::strategy_logistf}) is not among the available strategies: it models the detection of a protein
#' (presence/absence) through a binary response and does not return a fold change, which makes it incompatible with the
#' contrast table produced here.
#'
#' The scaling factor applied to each sample is stored, for every contrast, in the \code{scaling.factors} element of
#' \code{prolfqua.out}. A factor of 1 indicates a sample whose dispersion corresponds to the average of the samples of the
#' contrast, while values above or below 1 indicate a sample whose fold changes are respectively compressed or expanded by
#' the scaling. A warning is raised when the factors deviate more than 15\% from unity.
#'
#' @import dplyr
#' @import ggplot2
#' @import patchwork
#' @import ggtext
#' @import progress
#' @importFrom purrr pmap
#' @importFrom RColorBrewer brewer.pal
#' @importFrom grDevices colorRampPalette
#' @importFrom reshape2 melt
#' @importFrom stats sd
#'
#' @author Sebastian Gregoricchio
#'
#' @return An object of class \code{DEprot.analyses}
#'
#' @examplesIf requireNamespace("prolfqua", quietly = TRUE)
#' dpo <- run.diff.analyses.prolfqua(DEprot.object = DEprot::test.toolbox$dpo.imp,
#'                               contrast.list = list(c("condition", "FBS", "6h.DMSO"),
#'                                                    c("condition", "6h.10nM.E2", "6h.DMSO")),
#'                               strategy = "lm",
#'                               linear.FC.th = 1.2)
#'
#'
#' # Counts already normalized: the re-normalization of prolfqua can be skipped
#' dpo <- run.diff.analyses.prolfqua(DEprot.object = DEprot::test.toolbox$dpo.norm,
#'                               contrast.list = list(c("condition", "FBS", "6h.DMSO")),
#'                               strategy = "lm",
#'                               robust.scaling = FALSE,
#'                               which.data = "normalized",
#'                               linear.FC.th = 1.2)
#'
#'
#' @export run.diff.analyses.prolfqua

run.diff.analyses.prolfqua =
  function(DEprot.object,
           contrast.list,
           replicate.column = NULL,
           linear.FC.th = 2,
           linear.FC.unresp.range = c(1/1.1, 1.1),
           FDR.th = 0.05,
           strategy = "lm",
           moderate.variance = FALSE,
           robust.scaling = TRUE,
           up.color = "indianred",
           down.color = "steelblue",
           unresponsive.color = "purple",
           null.color = "gray",
           which.data = "imputed",
           overwrite.analyses = FALSE) {

    # ### Packages
    # require(dplyr)
    # require(limma)
    # require(ggplot2)
    # require(patchwork)

    ### prolfqua is optional (Suggests): it is distributed by Bioconductor
    .require.package(package = "prolfqua",
                     repo = "Bioconductor",
                     reason = "perform the differential analyses with 'run.diff.analyses.prolfqua'")


    ### check object and extract metadata table
    if (!methods::is(DEprot.object, "DEprot")) {
      stop("The input must be an object of class 'DEprot' or 'DEprot.analyses.")
    }

    meta.tb = DEprot.object@metadata



    ### Check contrasts
    stored.contrasts = .deprot_analysis_slot(DEprot.object, "contrasts", default = NA)

    if (all(is.na(stored.contrasts))) {
      if ("character" %in% class(contrast.list)) {
        contrasts = list(contrast.list)
      } else if ("list" %in% class(contrast.list)) {
        contrasts = contrast.list
      } else {
        stop("The 'contrast.list' must be a list of 3-elements vectors indicating: metadata_column, variable_1, variable_2.")
        #return(DEprot.object)
      }

    } else if (overwrite.analyses == FALSE) {
      stop("The DEprot object contains already a contrast list.\n",
           "       To overwrite the contrast list set the parameter `overwrite.analyses = TRUE`")
      #return(DEprot.object)
    } else {
      if ("character" %in% class(contrast.list)) {
        contrasts = list(contrast.list)
      } else if ("list" %in% class(contrast.list)) {
        contrasts = contrast.list
      } else {
        stop("The 'contrast.list' must be a list of 3-elements vector indicating: metadata_column, variable_1, variable_2.")
        #return(DEprot.object)
      }
    }


    # check the presence of columns and variables in the contrast
    contrasts.info = list()

    for (i in 1:length(contrasts)) {
      if (!(contrasts[[i]][1] %in% colnames(meta.tb))) {
        stop(paste0("The column indicated in the contrast #", i, " ('",contrasts[[i]][1],"'), it is not available in the metadata table."))
        #return(DEprot.object)
      } else if (!(contrasts[[i]][2] %in% meta.tb[,contrasts[[i]][1]])) {
        stop(paste0("In the contrast #", i, " ('",contrasts[[i]][1],"'), the first variable ('",contrasts[[i]][2],"') is not available."))
        #return(DEprot.object)
      } else if (!(contrasts[[i]][3] %in% meta.tb[,contrasts[[i]][1]])) {
        stop(paste0("In the contrast #", i, " ('",contrasts[[i]][1],"'), the first variable ('",contrasts[[i]][3],"') is not available."))
        #return(DEprot.object)
      } else {

        # Collect info
        contrasts.info[[i]] = list(metadata.column = contrasts[[i]][1],
                                   var.1 = contrasts[[i]][2],
                                   var.2 = contrasts[[i]][3],
                                   group.1 = meta.tb[meta.tb[,contrasts[[i]][1]] == contrasts[[i]][2],"column.id"],
                                   group.2 = meta.tb[meta.tb[,contrasts[[i]][1]] == contrasts[[i]][3],"column.id"],
                                   paired.test = FALSE)
        names(contrasts.info)[i] = paste0(contrasts[[i]][1], "_", contrasts[[i]][2], ".vs.", contrasts[[i]][3])
      }
    }


    ## Check strategy compatibility
    if (!(tolower(strategy) %in% c("lm", "glm", "rlm", "lmer"))) {
      stop(paste0("The `strategy` is not recognized. Please indicate a strategy among 'lm', 'glm', 'rlm', 'lmer'.\n",
                  "Firth's bias-reduced logistic regression ('logistf') models the detection of a protein (presence/absence) through a binary response ",
                  "and does not return a fold change, so it cannot be used to compute this contrast."))
    }

    if (is.null(replicate.column)) {
      if (!(tolower(strategy) %in% c("lm", "glm", "rlm"))) {
        stop("The `replicate.column` is not provided. Which means that only linear models ('lm', 'rlm') can be applied.\nChange the `strategy` to 'lm' or 'rlm', or provide the column of the metadata corresponsing to the replicates.")
      }
    } else {
      if (!(replicate.column %in% colnames(DEprot.object@metadata))) {
        stop("The `replicate.column` is not present in the metadata of the object.")
      }
    }



    ### Check and extract table
    if (tolower(which.data) == "raw") {
      if (!is.null(DEprot.object@raw.counts)) {
        mat = DEprot.object@raw.counts
        data.used = "raw"
      } else {
        stop(paste0("Use of RAW counts was required, but not available.\n",
                    "Please indicated a count type among 'raw', 'normalized', 'imputed', using the option 'which.data'."))
        #return(DEprot.object)
      }
    } else if (tolower(which.data) %in% c("norm", "normalized", "normal")) {
      if (!is.null(DEprot.object@norm.counts)) {
        mat = DEprot.object@norm.counts
        data.used = "normalized"
      } else {
        stop(paste0("Use of NORMALIZED counts was required, but not available.\n",
                    "Please indicated a count type among 'raw', 'normalized', 'randomized, 'imputed', using the option 'which.data'."))
        #return(DEprot.object)
      }
    } else if (tolower(which.data) %in% c("imputed", "imp", "impute")) {
      if (!is.null(DEprot.object@imputed.counts)) {
        mat = DEprot.object@imputed.counts
        data.used = "imputed"
      } else {
        stop(paste0("Use of IMPUTED counts was required, but not available.\n",
                    "Please indicated a count type among 'raw', 'normalized', 'randomized, 'imputed', using the option 'which.data'."))
        #return(DEprot.object)
      }
    } else if (tolower(which.data) %in% c("randomized", "random")) {
      if (!is.null(DEprot.object@random.counts)) {
        mat = DEprot.object@random.counts
        data.used = "randomized"
      } else {
        stop(paste0("Use of RANDOMIZED counts was required, but not available.\n",
                    "Please indicated a count type among 'raw', 'normalized', 'randomized, 'imputed', using the option 'which.data'."))
        #return(DEprot.object)
      }
    } else {
      stop(paste0("The 'which.data' value is not recognized.\n",
                  "Please indicated a count type among 'raw', 'normalized', 'randomized, 'imputed', using the option 'which.data'."))
      #return(DEprot.object)
    }



    ## Convert table to log2
    if (!is.numeric(DEprot.object@log.base)) {
      warning("The log.base is not numeric, linear counts are assumed. Counts matrix will be converted to log2+1 values to analyze the data.")
      mat.log2 = log2(mat + 1)
    } else if (as.numeric(DEprot.object@log.base) != 2) {
      warning("The log.base is not 2, counts will be converted to log2 values to analyze the data.")
      mat.log2 = log2(DEprot.object@log.base^mat)
    } else {
      mat.log2 = mat
    }




    #################################################
    ## Set-up progress bar
    pb = progress::progress_bar$new(format = "(:spin) :bar :percent [Elapsed time: :elapsedfull || ETA: :eta]",
                                    total = length(contrasts.info),
                                    complete = "\u2588",   # Completion bar character
                                    incomplete = "\u2591", # Incomplete bar character
                                    current = "\u2592",    # Current bar character
                                    clear = TRUE,        # If TRUE, clears the bar when finish
                                    width = 120)       # Width of the progress bar


    ## Compute prolfqua-based analyses
    linear.FC.unresp.range = sort(linear.FC.unresp.range)

    # specify model
    modelFunction = switch(tolower(strategy),
                           glm = prolfqua::strategy_lm("log_protein_abundance ~ Group"),
                           lm = prolfqua::strategy_lm("log_protein_abundance ~ Group"),
                           lmer = prolfqua::strategy_lmer("log_protein_abundance ~ Group + (1|rep)"),
                           rlm = prolfqua::strategy_rlm("log_protein_abundance ~ Group"))

    diff.analyses.list = list()

    for (i in 1:length(contrasts.info)) {
      # Filter metadata table
      meta.filt =
        meta.tb %>%
        dplyr::filter(column.id %in% c(contrasts.info[[i]]$group.1, contrasts.info[[i]]$group.2))

      meta.filt$Group = meta.filt[,contrasts.info[[i]]$metadata.column]
      meta.filt$Sample = meta.filt$column.id

      if (is.null(replicate.column)) {
        meta.filt = meta.filt %>% dplyr::select(Sample, Group)
      } else {
        meta.filt =
          meta.filt %>%
          dplyr::select(Sample, Group, dplyr::all_of(replicate.column)) %>%
          dplyr::rename(rep = dplyr::all_of(replicate.column))
      }



      # Filter matrix
      mat.filt = data.frame(mat.log2[,c(contrasts.info[[i]]$group.1, contrasts.info[[i]]$group.2)], check.names = FALSE)
      mat.filt$protein_Id = rownames(mat.filt)
      mat.filt.long = reshape2::melt(data = mat.filt, value.name = "Intensity", variable.name = "Sample", id.vars = "protein_Id")



      # Combine metadata and log2 matrix
      combo.table.long = dplyr::inner_join(meta.filt, mat.filt.long, by = "Sample")
      combo.table.long$Group = make.names(combo.table.long$Group)
      combo.table.long$isotopeLabel = "light"


      # # create TableAnnotation and AnalysisConfiguration
      # atable = prolfqua::AnalysisTableAnnotation$new()
      # atable$fileName = "Sample"
      # atable$workIntensity = "Intensity"
      # atable$hierarchy[["protein_Id"]] = "protein_Id"
      # atable$factors[["Group"]] = "Group"
      #
      # if (!is.null(replicate.column)) {
      #   atable$factors[["rep"]] = "rep"
      # }
      #
      # config = prolfqua::AnalysisConfiguration$new(atable)


      # create TableAnnotation and AnalysisConfiguration
      # if (!requireNamespace("prolfqua", quietly = TRUE)) {
      #   stop("Package 'prolfqua' is required for this analysis. Please install it.")
      # }

      prolfqua.ns <- asNamespace("prolfqua")

      if ("AnalysisTableAnnotation" %in% names(prolfqua.ns)) {
        ## Old API (< 1.6.x)
        ATA    = get("AnalysisTableAnnotation", envir = prolfqua.ns)
        AConf  = get("AnalysisConfiguration",   envir = prolfqua.ns)

        atable = ATA$new()
        atable$fileName = "Sample"
        atable$workIntensity = "Intensity"
        atable$hierarchy[["protein_Id"]] = "protein_Id"
        atable$factors[["Group"]] = "Group"
        if (!is.null(replicate.column)) {atable$factors[["rep"]] = "rep"}
        config = AConf$new(atable)

      } else {
        ## New API (>= 1.6.x)
        AConf  = get("AnalysisConfiguration", envir = prolfqua.ns)
        config = AConf$new()
        config$file_name = "Sample"
        config$work_intensity = "Intensity"
        config$hierarchy[["protein_Id"]] = "protein_Id"
        config$factors[["Group"]] = "Group"
        if (!is.null(replicate.column)) {config$factors[["rep"]] = "rep"}
      }


      # Build LFQData object
      analysis_data = suppressMessages(suppressWarnings(prolfqua::setup_analysis(combo.table.long, config)))
      lfqdata = suppressWarnings(prolfqua::LFQData$new(analysis_data, config))

      ## The counts are handed to prolfqua already in log2 scale. Declaring it here avoids a second
      ## log2 transformation on top of the first one: the values are used for the fit as they are
      ## stored in the object, without passing through the linear scale.
      lfqdata$is_transformed(TRUE)


      ## transform intensities
      ## Before the fit prolfqua re-normalizes each sample: the median of the sample is subtracted and the
      ## values are divided by its MAD, expressed relatively to the average MAD of the samples. On counts
      ## already normalized within DEprot this is a second normalization applied on top of the first one,
      ## and it is skipped when 'robust.scaling = FALSE'.
      transformer = suppressMessages(suppressWarnings(lfqdata$get_Transformer()))

      ## Scaling factors that the robust scaling applies to each sample, collected before the
      ## transformation: a factor of 1 corresponds to a sample whose dispersion is the average one, while
      ## values above or below 1 indicate fold changes respectively compressed or expanded by the scaling.
      robscales = tryCatch(expr = suppressMessages(suppressWarnings(transformer$get_scales())),
                           error = function(e){NULL})

      if (!is.null(robscales)) {
        scaling.factors =
          data.frame(sample.id = names(robscales$mads),
                     median = as.numeric(robscales$medians),
                     mad = as.numeric(robscales$mads),
                     scaling.factor = as.numeric(robscales$mads) / mean(as.numeric(robscales$mads), na.rm = TRUE))

        max.deviation = max(abs(scaling.factors$scaling.factor - 1), na.rm = TRUE)

        if (isTRUE(robust.scaling) & isTRUE(max.deviation > 0.15)) {
          warning("In the contrast '", names(contrasts.info)[i], "' the robust scaling of prolfqua rescales the samples by a factor deviating up to ",
                  round(max.deviation*100, 1), "% from the average dispersion, and the estimated fold changes are affected accordingly. ",
                  "Set 'robust.scaling = FALSE' if the counts have been normalized already (see 'prolfqua.out$scaling.factors').")
        }
      } else {
        scaling.factors = NULL
      }

      if (isTRUE(robust.scaling)) {
        lfqpro = suppressMessages(suppressWarnings(transformer$robscale()$lfq))
      } else {
        lfqpro = suppressMessages(suppressWarnings(transformer$lfq))
      }
      lfqpro$rename_response("log_protein_abundance")

      ## fit models to lfqpro data
      mod = suppressMessages(prolfqua::build_model(lfqpro, modelFunction))

      Contr = paste0("Group",make.names(contrasts.info[[i]]$var.1)," - Group",make.names(contrasts.info[[i]]$var.2))
      #names(Contr) = paste0(make.names(contrasts.info[[i]]$var.1),"vs",make.names(contrasts.info[[i]]$var.2))
      names(Contr) = names(contrasts.info)[i]


      if (moderate.variance == FALSE) {
        contrastX = prolfqua::Contrasts$new(mod, Contr)
      } else {
        contrastX = prolfqua::ContrastsModerated$new(mod, Contr)
      }

      # Get final results
      contrdf = suppressMessages(contrastX$get_contrasts())



      # means and FoldChange
      diff.tb =
        data.frame(prot.id = rownames(mat.log2),
                   basemean.log2 = rowMeans(mat.log2[,c(contrasts.info[[i]]$group.1, contrasts.info[[i]]$group.2), drop = FALSE], na.rm = TRUE),
                   log2.mean.group1 = rowMeans(mat.log2[,contrasts.info[[i]]$group.1, drop = FALSE], na.rm = TRUE),
                   log2.mean.group2 = rowMeans(mat.log2[,contrasts.info[[i]]$group.2, drop = FALSE], na.rm = TRUE))

      diff.tb =
        dplyr::left_join(x = diff.tb,
                         y = contrdf,
                         by = c("prot.id" = "protein_Id")) %>%
        dplyr::rename(log2.Fold_group1.vs.group2 = diff,
                      padj = FDR) %>%
        dplyr::select(prot.id, basemean.log2, log2.mean.group1, log2.mean.group2, log2.Fold_group1.vs.group2, p.value, padj, statistic, df)




      ## Define signif status
      de.status =
        function(FC, p) {
          ifelse(p < FDR.th,
                 yes = ifelse(abs(FC) >= log2(linear.FC.th),
                              yes = ifelse(sign(FC) == 1,
                                           yes = contrasts.info[[i]]$var.1,
                                           no = contrasts.info[[i]]$var.2),
                              no = "null"),
                 no = ifelse(FC >= log2(linear.FC.unresp.range[1]) & FC <= log2(linear.FC.unresp.range[2]),
                             yes = "unresponsive",
                             no = "null"))
        }

      diff.tb$diff.status =
        unlist(purrr::pmap(.l = list(FC = diff.tb$log2.Fold_group1.vs.group2,
                                     p = diff.tb$padj),
                           .f = function(FC,p){de.status(FC,p)}))

      diff.tb =
        diff.tb %>%
        dplyr::mutate(diff.status = factor(diff.status,
                                           levels = c(contrasts.info[[i]]$var.2,
                                                      contrasts.info[[i]]$var.1,
                                                      "unresponsive",
                                                      "null")))

      diff.tb$diff.status[is.na(diff.tb$diff.status)] = "null"


      ## Compute per-group dispersion (standard deviation and standard error of the mean)
      ## and append it, together with the standard error of the log2 Fold Change, at the end of the table.
      ## Sample sizes are computed per protein (on non-NA values) so that the values remain
      ## correct also when non-imputed counts are used.
      mat.log2.group1 = mat.log2[,contrasts.info[[i]]$group.1, drop = FALSE]
      mat.log2.group2 = mat.log2[,contrasts.info[[i]]$group.2, drop = FALSE]

      sd.group1 = apply(X = mat.log2.group1, MARGIN = 1, FUN = function(x){sd(x, na.rm = TRUE)})
      sd.group2 = apply(X = mat.log2.group2, MARGIN = 1, FUN = function(x){sd(x, na.rm = TRUE)})

      n.samples.group1 = rowSums(!is.na(mat.log2.group1))
      n.samples.group2 = rowSums(!is.na(mat.log2.group2))

      sem.group1 = ifelse(n.samples.group1 > 0, sd.group1 / sqrt(n.samples.group1), NA_real_)
      sem.group2 = ifelse(n.samples.group2 > 0, sd.group2 / sqrt(n.samples.group2), NA_real_)

      ## Standard error of the log2 Fold Change (equivalent of the 'lfcSE' column of DESeq2::results()).
      ## When 'moderate.variance = FALSE', prolfqua reports the standard error of the contrast
      ## estimate in the 'std.error' column (statistic = diff / std.error), which is used directly.
      ## When 'moderate.variance = TRUE', the 'statistic' returned is the moderated t-statistic,
      ## while 'std.error' is left un-moderated. The moderated standard error is therefore recovered
      ## from the identity t = estimate/SE, so that 'lfcSE' stays consistent with the reported
      ## 'statistic' and 'df' (and thus with the p-values) in both modes.
      if (moderate.variance == FALSE & "std.error" %in% colnames(contrdf)) {
        lfcSE = contrdf$std.error[match(diff.tb$prot.id, contrdf$protein_Id)]
      } else {
        lfcSE = diff.tb$log2.Fold_group1.vs.group2 / diff.tb$statistic
        lfcSE[!is.finite(lfcSE)] = NA_real_
      }

      ## Values are matched on the protein IDs rather than relying on the row order of the table,
      ## which results from a join and could therefore differ from the one of the counts matrix.
      row.idx = match(diff.tb$prot.id, rownames(mat.log2))

      diff.tb$sd.group1 = unname(sd.group1[row.idx])
      diff.tb$sem.group1 = unname(sem.group1[row.idx])
      diff.tb$sd.group2 = unname(sd.group2[row.idx])
      diff.tb$sem.group2 = unname(sem.group2[row.idx])
      diff.tb$lfcSE = unname(lfcSE)

      # -----------------------------------------------------------------------------------


      ## Run PCA
      PCA.data = DEprot::perform.PCA(DEprot.object = DEprot.object,
                                     sample.subset = c(contrasts.info[[i]]$group.1, contrasts.info[[i]]$group.2),
                                     which.data = which.data)

      scatter.PC1.2 = DEprot::PC.scatter.plot(DEprot.PCA.object = PCA.data, PC.x = 1, PC.y = 2, color.column = contrasts.info[[i]]$metadata.column, shape.column = NULL) + theme(legend.position = "none")
      if (length(unique(sign(PCA.data@PCs$PC1))) > 1){scatter.PC1.2 + geom_vline(xintercept = 0, colour = "gray", linetype = 2)}
      scatter.PC2.3 = DEprot::PC.scatter.plot(DEprot.PCA.object = PCA.data, PC.x = 3, PC.y = 2, color.column = contrasts.info[[i]]$metadata.column, shape.column = NULL)


      ## Run Correlations
      corr.data.pearson = DEprot::correlation.heatmap.plot(DEprot.object = DEprot.object,
                                                           correlation.method = "pearson",
                                                           sample.subset = c(contrasts.info[[i]]$group.1, contrasts.info[[i]]$group.2),
                                                           which.data = which.data,
                                                           correlation.scale.limits = c(NA,1))

      corr.data.spearman = DEprot::correlation.heatmap.plot(DEprot.object = DEprot.object,
                                                            correlation.method = "spearman",
                                                            sample.subset = c(contrasts.info[[i]]$group.1, contrasts.info[[i]]$group.2),
                                                            which.data = which.data,
                                                            correlation.scale.limits = c(NA,1))



      ## Define params and counts
      colors.plots = c(up.color, down.color, null.color, unresponsive.color)
      names(colors.plots) = c(contrasts.info[[i]]$var.1, contrasts.info[[i]]$var.2, "null", "unresponsive")


      ### Summarize the number of diff proteins
      n.diff =
        data.frame(diff.tb %>%
                     dplyr::group_by(diff.status, .drop = FALSE) %>%
                     dplyr::summarise(n = n(),
                                      median.FoldChange = median(log2.Fold_group1.vs.group2)))


      ## Make volcano plot
      volcano =
        ggplot(diff.tb,
               aes(x = log2.Fold_group1.vs.group2,
                   y = -log10(padj),
                   color = diff.status)) +
        geom_point(stroke = NA,
                   alpha = 0.5,
                   size = 2) +
        scale_color_manual(values = colors.plots,
                           name = "Differential\nstatus",
                           drop = FALSE) +
        geom_hline(yintercept = -log10(FDR.th), linetype = 2, color = "gray40") +
        geom_vline(xintercept = c(-1,1)*log2(linear.FC.th), linetype = 2, color = "gray40") +
        ylab("-log<sub>10</sub>(*FDR*)") +
        #xlab(paste0("log<sub>2</sub>(Fold Change<sub>",contrasts.info[[i]]$var.1, "/", contrasts.info[[i]]$var.2,"</sub>)")) +
        xlab(paste0("log<sub>2</sub>(Fold Change<sub>",contrasts.info[[i]]$var.1,"</sup>/<sub>",contrasts.info[[i]]$var.2,"</sub></sub>)")) +
        ggtitle(paste0("**",contrasts.info[[i]]$var.1, "** *vs* **", contrasts.info[[i]]$var.2, "**")) +
        guides(color = guide_legend(override.aes = list(size = 3))) +
        theme_classic() +
        theme(axis.text.x.bottom = ggtext::element_markdown(color = "black"),
              axis.text.y.left = ggtext::element_markdown(color = "black"),
              axis.title.x = ggtext::element_markdown(color = "black"),
              axis.title.y = ggtext::element_markdown(color = "black"),
              axis.ticks = element_line(color = "black"),
              plot.title = ggtext::element_markdown(color = "black", hjust = 0.5),
              aspect.ratio = 1)

      x.max = max(abs(ggplot_build(volcano)$layout$panel_params[[1]]$x.range))

      volcano =
        volcano +
        xlim(c(-1,1)*x.max) +
        annotate(geom = "text",
                 x = -Inf, y = +Inf,
                 color = colors.plots[2],
                 hjust = -0.2, vjust = 1.5,
                 label = paste0("n = ",n.diff[n.diff$diff.status == contrasts.info[[i]]$var.2,"n"])) +
        annotate(geom = "text",
                 x = +Inf, y = +Inf,
                 hjust = 1.2, vjust = 1.5,
                 color = colors.plots[1],
                 label = paste0("n = ",n.diff[n.diff$diff.status == contrasts.info[[i]]$var.1,"n"]))



      ## Make MA-plot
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
        scale_fill_gradientn(colours = colorRampPalette(colors = RColorBrewer::brewer.pal(9, "Blues"))(101),
                             name = "Count")


      if (sum((n.diff %>% dplyr::filter(!(diff.status %in% c("unresponsive", "null"))))$n, na.rm = TRUE) > 0) {
        ma.plot =
          ma.plot +
          geom_point(data = dplyr::filter(diff.tb, diff.status %in% c(contrasts.info[[i]]$var.1,contrasts.info[[i]]$var.2)),
                     mapping = aes(x = basemean.log2,
                                   y = log2.Fold_group1.vs.group2,
                                   color = diff.status),
                     alpha = 0.5,
                     size = 2,
                     stroke = NA,
                     show.legend = TRUE,
                     inherit.aes = FALSE) +
          scale_color_manual(values = colors.plots, name = "Differential\nstatus", drop = FALSE)
      }

      ma.plot =
        ma.plot +
        geom_hline(yintercept = c(-1,1)*log2(linear.FC.th), linetype = 2, color = "gray40") +
        geom_hline(yintercept = 0, linetype = 1, color = "steelblue") +
        theme_classic() +
        xlab("log<sub>2</sub>(Base Mean)") +
        ylab(paste0("log<sub>2</sub>(Fold Change<sub>",contrasts.info[[i]]$var.1,"</sup>/<sub>",contrasts.info[[i]]$var.2,"</sub></sub>)")) +
        ggtitle(paste0("**",contrasts.info[[i]]$var.1, "** *vs* **", contrasts.info[[i]]$var.2, "**")) +
        scale_x_continuous(expand = c(0,0)) +
        annotate(geom = "text",
                 x = -Inf, y = -Inf,
                 color = colors.plots[2],
                 hjust = -0.2, vjust = -0.5,
                 label = paste0("n = ",n.diff[n.diff$diff.status == contrasts.info[[i]]$var.2,"n"])) +
        annotate(geom = "text",
                 x = -Inf, y = +Inf,
                 hjust = -0.2, vjust = 1.5,
                 color = colors.plots[1],
                 label = paste0("n = ",n.diff[n.diff$diff.status == contrasts.info[[i]]$var.1,"n"])) +
        theme(axis.ticks = element_line(color = "black"),
              axis.text = element_text(color = "black"),
              axis.title.x = ggtext::element_markdown(color = "black"),
              axis.title.y = ggtext::element_markdown(color = "black"),
              plot.title = ggtext::element_markdown(color = "black", hjust = 0.5),
              aspect.ratio = 0.6)

      y.max = max(abs(ggplot_build(ma.plot)$layout$panel_params[[1]]$y.range))
      ma.plot = ma.plot + scale_y_continuous(expand = c(0,0), limits = c(-1,1)*y.max)


      ### rename columns
      colnames(diff.tb) = gsub("group1", contrasts.info[[i]]$var.1, colnames(diff.tb))
      colnames(diff.tb) = gsub("group2", contrasts.info[[i]]$var.2, colnames(diff.tb))
      colnames(n.diff) = gsub("group1", contrasts.info[[i]]$var.1, colnames(n.diff))
      colnames(n.diff) = gsub("group2", contrasts.info[[i]]$var.2, colnames(n.diff))


      ### Build list
      diff.analyses.list[[i]] = list(results = diff.tb %>% dplyr::rename(FDR = padj),
                                     n.diff =  n.diff,
                                     PCA.data = PCA.data,
                                     PCA.plots = (scatter.PC1.2 | scatter.PC2.3) / PCA.data@cumulative.PC.plot,
                                     correlations = corr.data.pearson@heatmap | corr.data.spearman@heatmap,
                                     volcano = volcano,
                                     MA.plot = ma.plot,
                                     statistic.distribution = DEprot::identify.distribution(diff.tb$statistic),
                                     prolfqua.out = list(LFQ.data = lfqpro,
                                                         scaling.factors = scaling.factors,
                                                         model = mod,
                                                         contrast = contrastX,
                                                         full.results = contrdf))

      pb$tick()
    } #END diff analyses

    names(diff.analyses.list) = names(contrasts.info)


    ### Make DEprot.analyses object
    DEprot.object.analyses =
      new(Class = "DEprot.analyses",
          metadata = DEprot.object@metadata,
          protein.info = .get.protein.info(DEprot.object),
          raw.counts = DEprot.object@raw.counts,
          norm.counts =  DEprot.object@norm.counts,
          random.counts =  DEprot.object@random.counts,
          imputed.counts = DEprot.object@imputed.counts,
          log.base = DEprot.object@log.base,
          log.transformed = DEprot.object@log.transformed,
          imputed = DEprot.object@imputed,
          imputation.method = DEprot.object@imputation.method,
          normalized = DEprot.object@normalized,
          normalization.method = DEprot.object@normalization.method,
          randomized = DEprot.object@randomized,
          randomization.method = DEprot.object@randomization.method,
          boxplot.raw = DEprot.object@boxplot.raw,
          boxplot.norm = DEprot.object@boxplot.norm,
          boxplot.random = DEprot.object@boxplot.random,
          boxplot.imputed = DEprot.object@boxplot.imputed,
          analyses.result.list = diff.analyses.list,
          contrasts = contrasts.info,
          differential.analyses.params = list(linear.FC.th = linear.FC.th,
                                              linear.FC.unresp.range = linear.FC.unresp.range,
                                              padj.th = FDR.th,
                                              padj.method = "effective FDR",
                                              counts.used = data.used,
                                              stat.test = "prolfqua",
                                              replicate.column = replicate.column,
                                              strategy = list(strategy.id = strategy,
                                                              model.function = modelFunction),
                                              moderate.variance = moderate.variance,
                                              robust.scaling = robust.scaling))

    return(DEprot.object.analyses)
  } # END function
