# A sufficient check for separation in category c. If its positive counts
# all lie on one supporting line in (x,z), a linear change to the c logit
# can lower it at zero-count sites without affecting any positive ones.
# This is specific to this three-category design.
separation <- function(x, z) {
  boundary <- chull(x, z)
  edges <- cbind(boundary, c(boundary[-1], boundary[1]))
  s <- vapply(
    seq_len(nrow(edges)),
    function(i) {
      u <- edges[i, 1]
      v <- edges[i, 2]
      h <- (x - x[u]) * (z[v] - z[u]) - (z - z[u]) * (x[v] - x[u])
      h <- h / max(abs(h))
      h * ifelse(sum(h) > 0, -1, 1)
    },
    numeric(length(x))
  )
  stopifnot(max(s) < 1e-10)
  s
}

# A positive set contained in a single face admits such a direction.
# This is a sufficient condition for nonexistence of a finite maximiser.
# It is not a general separation detector. Both category logit designs
# contain the same covariates, so the reference can also be singled out.
support_check <- function(d, setting, n) {
  slopes <- setting$design != "intercept"
  multi <- setting$design %in% c("multi", "rare")
  h <- if (multi) {
    separation(d$x, d$z)
  } else if (slopes) {
    cbind(d$x - 1, -1 - d$x)
  } else {
    matrix(-1, d$n, 1)
  }
  face <- abs(h) < 1e-10
  max_count <- max(colSums(face))
  on_face <- function(present) {
    if (sum(present) > max_count) {
      return(FALSE)
    }
    any(colSums(!face[present, , drop = FALSE]) == 0L)
  }
  set.seed(setting$seed)
  ans <- replicate(n, {
    y <- draw(d)
    occupancy <- colSums(y > 0)
    candidate <- which(occupancy <= max_count)
    marker <- if (length(candidate)) {
      any(vapply(candidate, function(k) on_face(y[, k] > 0), TRUE))
    } else {
      FALSE
    }
    c(
      occupied_c = unname(occupancy[3]),
      count_c = sum(y[, 3]),
      separated = as.numeric(marker)
    )
  })
  data.frame(
    occupied_c = ans[1, ],
    count_c = ans[2, ],
    separated = as.logical(ans[3, ])
  )
}
