# Reserved column names written into the data immediately before a glm() call,
# so that glm() reads the weights from the data rather than from a local
# variable that a user's data column of the same name could shadow. Declared
# here so that R CMD check does not report them as undefined globals.

#' @importFrom utils globalVariables
NULL

globalVariables(c("weights___", "augmented_weights___"))
