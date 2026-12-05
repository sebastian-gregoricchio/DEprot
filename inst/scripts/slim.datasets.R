################################################################################
# slim.objects
#
# The plots stored in the DEprot objects (boxplots, volcano, PCA, enrichment
# plots, ...) keep a reference to the environment of the function that built
# them. That environment contains the whole analysis, including the plots built
# before, hence a small object can take hundreds of MB once serialized.
#
# slim.objects() replaces every environment of a DEprot function with a new one
# containing only the variables used by the plots (aesthetics, labellers, ...).
# The plots are not modified otherwise.
#
# Used by mydataset.R before saving the package datasets.
################################################################################

slim.objects =
  function(object) {

    dep.ns = asNamespace("DEprot")

    ### environments to replace: the frames of the DEprot functions
    is.frame = function(e) {
      is.environment(e) &&
        !identical(e, dep.ns) &&
        !isNamespace(e) &&
        identical(topenv(e), dep.ns)
    }

    is.skipped.env = function(e) {
      identical(e, globalenv()) || identical(e, baseenv()) || identical(e, emptyenv()) ||
        isNamespace(e) || environmentName(e) %in% search()
    }

    replacements = new.env()  # one entry for each frame replaced
    visited = new.env()       # environments already walked

    ## format() cannot be used: ggproto objects are environments with their own format method
    env.key = function(e) {rlang::obj_address(e)}

    get.replacement = function(frame) {
      k = env.key(frame)
      if (!exists(k, envir = replacements, inherits = FALSE)) {
        parent.frame.env = parent.env(frame)
        new.parent = if (is.frame(parent.frame.env)) get.replacement(parent.frame.env)$new else parent.frame.env
        assign(k, list(old = frame, new = new.env(parent = new.parent),
                       needed = character(0), copied = character(0)),
               envir = replacements)
      }
      get(k, envir = replacements, inherits = FALSE)
    }

    ### record the symbols used by an expression or a function evaluated in 'frame'
    add.needed = function(frame, symbols) {
      ## the symbol is copied from the frame where it is defined
      for (s in unique(symbols)) {
        e = frame
        while (is.frame(e)) {
          if (exists(s, envir = e, inherits = FALSE)) {
            r = get.replacement(e)
            r$needed = union(r$needed, s)
            assign(env.key(e), r, envir = replacements)
            break
          }
          e = parent.env(e)
        }
      }
    }

    walk = function(x) {

      ## environments
      if (is.environment(x)) {
        if (is.frame(x)) {return(get.replacement(x)$new)}
        if (is.skipped.env(x)) {return(x)}
        k = env.key(x)
        if (exists(k, envir = visited, inherits = FALSE)) {return(x)}
        assign(k, TRUE, envir = visited)
        ## frames of ggplot2::ggproto(), kept alive by the 'super' function of every ggproto object.
        ## 'super' only evaluates '_inherit' in 'env' (the frame of the function that called
        ## ggproto()), but that frame and '...' chain back to the DEprot function that built the
        ## plot. 'env' is replaced by an environment containing only the variables used by
        ## '_inherit', while '...' and 'members' (already copied in the ggproto object) are removed.
        if (all(c("_inherit", "find_super", "env") %in% ls(x, all.names = TRUE))) {
          for (n in intersect(c("...", "members"), ls(x, all.names = TRUE))) {rm(list = n, envir = x)}
          caller = get("env", envir = x, inherits = FALSE)
          if (is.environment(caller) && !is.skipped.env(caller)) {
            caller.slim = new.env(parent = parent.env(caller))
            for (s in all.names(get("_inherit", envir = x, inherits = FALSE))) {
              if (exists(s, envir = caller, inherits = FALSE)) {
                assign(s, walk(get(s, envir = caller, inherits = FALSE)), envir = caller.slim)
              }
            }
            assign("env", caller.slim, envir = x)
          }
        }
        for (n in ls(x, all.names = TRUE)) {
          if (bindingIsActive(n, x)) {next}
          ## symbols (including empty arguments) do not need to be walked
          v.list = mget(n, envir = x, inherits = FALSE)
          if (is.symbol(v.list[[1]])) {next}
          v = v.list[[1]]
          nv = walk(v)
          if (!identical(v, nv)) {
            locked = bindingIsLocked(n, x)
            if (locked) {unlockBinding(n, x)}
            assign(n, nv, envir = x)
            if (locked) {lockBinding(n, x)}
          }
        }
        return(x)
      }

      ## functions (closures)
      if (typeof(x) == "closure") {
        e = environment(x)
        if (is.frame(e)) {
          add.needed(e, c(all.names(body(x)), unlist(lapply(formals(x), all.names))))
          environment(x) = get.replacement(e)$new
        } else {
          walk(e)
        }
        return(x)
      }

      ## quosures and formulas
      if (inherits(x, c("quosure", "formula"))) {
        e = attr(x, ".Environment")
        if (is.frame(e)) {
          add.needed(e, all.names(x))
          attr(x, ".Environment") = get.replacement(e)$new
        }
        return(x)
      }

      ## atomic vectors and language objects do not contain environments
      if (is.atomic(x) || typeof(x) %in% c("symbol", "language", "builtin", "special", "externalptr")) {
        return(x)
      }

      ## lists
      if (typeof(x) == "list") {
        for (i in seq_along(x)) {
          v = x[[i]]
          if (!is.null(v)) {
            nv = walk(v)
            if (!identical(v, nv)) {x[i] = list(nv)}
          }
        }
      }

      ## attributes (slots of S4 objects, properties of S7 objects)
      for (a in setdiff(names(attributes(x)), c("names", "class", "dim", "dimnames", "row.names", "levels"))) {
        v = attr(x, a, exact = TRUE)
        nv = walk(v)
        if (!identical(v, nv)) {attr(x, a) = nv}
      }

      return(x)
    } # END walk


    slim = walk(object)

    ### copy the variables used by the plots into the new environments
    repeat {
      pending = FALSE
      for (k in ls(replacements)) {
        r = get(k, envir = replacements)
        to.copy = setdiff(r$needed, r$copied)
        if (length(to.copy) == 0) {next}
        pending = TRUE
        r$copied = union(r$copied, to.copy)
        assign(k, r, envir = replacements)
        for (s in to.copy) {
          v = tryCatch(get(s, envir = r$old, inherits = FALSE), error = function(e) NULL)
          if (!is.null(v)) {assign(s, walk(v), envir = r$new)}
        }
      }
      if (!pending) {break}
    }

    return(slim)
  } # END slim.objects
