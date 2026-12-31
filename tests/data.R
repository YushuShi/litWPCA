library(litWPCA)
reject <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
r <- data.frame(feature = c("a","b","c","d","e"), study = c(1,1,1,1,2),
                z = c(0,-2,NA,4,3), n = c(100,100,100,NA,80), gap = c(0,1,1,0,NA))
m <- literature_matrix(r, letters[1:6], c(2,1,3))
stopifnot(identical(colnames(m$x), c("2","1","3")),
          m$x["a","1"] == 0, m$weights["a","1"] == 100,
          m$x["b","1"] == -0.2, m$weights["b","1"] == 100*exp(-1),
          all(is.na(m$x[3:6,])), sum(m$supported) == 2,
          sum(m$column_supported) == 1,
          literature_matrix(r, lambda = 0)$weights[2,1] == 100,
          literature_matrix(r[1:2,1:4])$weights[2,1] == 100,
          !any(literature_matrix(r[FALSE,], "z", 1)$supported),
          reject(literature_matrix(rbind(r, r[1,]))),
          reject(literature_matrix(r, studies = 1)),
          reject(literature_matrix(r, features = c(letters, "a"))),
          reject(literature_matrix(r, lambda = -1)),
          reject(literature_matrix(transform(r, gap = -1))),
          reject(literature_matrix(transform(r, n = 0))),
          reject(literature_matrix(transform(r, z = Inf))),
          reject(literature_matrix(transform(r, study = ""))))
d <- zhu_example()
stopifnot(identical(dim(d$x), c(480L,47L)), sum(d$weights > 0) == 5112,
          sum(d$supported) == 473, sum(d$column_supported) == 42,
          all(is.na(d$x) == (d$weights == 0)),
          identical(d$taxa$species, rownames(d$x)),
          identical(d$reference$species, rownames(d$x)),
          identical(d$studies$study, colnames(d$x)),
          all(colSums(d$weights > 0) == d$studies$usable),
          !("32235826" %in% colnames(d$x)))
fit <- weighted_pca(d$x, d$weights, seed = 20261204L)
stopifnot(abs(fit$r_squared - 0.9167838) < 1e-5,
          identical(fit$supported, d$supported),
          all(fit$scores[!d$supported, ] == 0))
