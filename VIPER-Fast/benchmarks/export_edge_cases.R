# Regenerate the small official aREA edge-case fixture, with no formula edits.
args <- commandArgs(trailingOnly=TRUE)
root <- args[[1]]
load_function <- function(file, name) {
  for (expr in parse(file)) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
        identical(expr[[2]], as.name(name))) eval(expr, envir=.GlobalEnv)
  }
}
load_function(file.path(root, "R", "viper.r"), "aREA")
load_function(file.path(root, "R", "internal.r"), "filterRowMatrix")
x <- matrix(c(0,2,0,3, 0,2,0,3, 0,2,0,3, 0,2,1,3, 1,2,1,3, 1,2,1,0),
            nrow=6, byrow=TRUE, dimnames=list(letters[1:6], paste0("cell", 1:4)))
reg <- list(TF=list(tfmode=setNames(c(1,-.3,0,.7,-1), c("a","b","e","f","missing")),
                    likelihood=c(1,.5,.3,.8,1)),
            unsigned=list(tfmode=setNames(c(0,0,0), c("b","d","f")), likelihood=c(.5,1,.6)))
result <- list(source="unmodified R aREA, viper 1.47.0", expression=x,
               matrix=aREA(x, reg, minsize=1, method="matrix"),
               loop=aREA(x, reg, minsize=1, method="loop"))
jsonlite::write_json(result, args[[2]], auto_unbox=TRUE, digits=17, pretty=TRUE)
