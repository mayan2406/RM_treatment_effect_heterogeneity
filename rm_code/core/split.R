# =============================================================================
# core/split.R                                                 OWNER: ASMITA
#
# Cuts the customers into two halves. The random forest learns on one half
# (aux), the BLP test runs on the other (main).
#
# make_split(data, design)  ->  the row numbers of the main half
# =============================================================================

make_split <- function(data, design) {
  N <- nrow(data)

  # no strata in the design -> plain random halves
  if (design %in% c("be", "cr", "be_het")) return(sort(sample.int(N, N %/% 2)))

  # stratified design -> halves within every stratum x treated/control cell
  cell     <- paste(data$stratum, data$d)
  u        <- runif(N)
  position <- ave(u, cell, FUN = rank)
  size     <- ave(u, cell, FUN = length)
  which(position <= size %/% 2)
}
