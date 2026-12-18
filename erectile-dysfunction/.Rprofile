## Every label in this model's R files is Korean.  R drops non-ASCII
## string literals at PARSE time when the session runs in a non-UTF-8
## locale ("unable to translate '<U+C911><U+C99D>' to native encoding"),
## which silently empties the Shiny tables rather than raising an error.
## The locale therefore has to be set before anything is parsed, which is
## what an .Rprofile is for.  R reads it from the working directory at
## start-up, so launching from this directory is enough:
##
##     Rscript -e 'shiny::runApp("ed_shiny_app.R")'
##
## From anywhere else, set the locale on the command line instead:
##
##     LANG=C.UTF-8 Rscript -e 'shiny::runApp("erectile-dysfunction/ed_shiny_app.R")'
if (!grepl("UTF-8", Sys.getlocale("LC_CTYPE"), ignore.case = TRUE)) {
  for (loc in c("C.UTF-8", "C.utf8", "en_US.UTF-8")) {
    if (suppressWarnings(Sys.setlocale("LC_CTYPE", loc)) != "") break
  }
  if (!grepl("UTF-8", Sys.getlocale("LC_CTYPE"), ignore.case = TRUE))
    warning("No UTF-8 locale available; Korean labels will not render.",
            call. = FALSE)
}
