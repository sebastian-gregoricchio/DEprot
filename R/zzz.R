.onAttach =
  function(libname, pkgname){
    msg = paste0("Loading required package: ", pkgname,"\n\n",
                 "If you are using `",pkgname,"` in your work please cite:\n",
                 "'Eickhoff et al. DEprot: a comprehensive R-package for the analyses of label-free quantitation mass-spectrometry data.\n",
                 " NAR Genomics and Bioinformatics (2026)'")
    packageStartupMessage(msg)
  }




.onLoad = function(libname, pkgname) {
  # Register instance-aware completion for $ and @ on every DEprot class.
  # registerS3method works whether or not utils exports .AtNames, so this
  # sidesteps the export-status question entirely.
  for (cls in .deprot_classes) {
    registerS3method(".DollarNames", cls, .deprot_complete_slots,
                     envir = asNamespace("utils"))
    registerS3method(".AtNames", cls, .deprot_complete_slots,
                     envir = asNamespace("utils"))
  }
}
