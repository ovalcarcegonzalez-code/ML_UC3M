install.packages("kernlab")   
library(kernlab)
set.seed(1)

# Graphs
random_tree <- function(n) {                     
  A <- matrix(0, n, n)
  for (v in 2:n) { u <- sample(1:(v - 1), 1); A[u, v] <- A[v, u] <- 1 }
  A
}
add_edge <- function(A) {                          # close one cycle
  free <- which(A == 0 & upper.tri(A), arr.ind = TRUE)
  e <- free[sample(nrow(free), 1), ]
  A[e[1], e[2]] <- A[e[2], e[1]] <- 1
  A
}
make_graphs <- function(m) {
  G <- lapply(1:m, function(i) random_tree(sample(8:12, 1)))
  y <- rep(c(1, -1), each = m / 2)
  G[y == 1] <- lapply(G[y == 1], add_edge)
  list(G = G, y = factor(y))
}

# strings
rand_seq <- function(L) paste(sample(c("A", "C", "G", "T"), L, replace = TRUE), collapse = "")
make_strings <- function(n, L = 40, motif = "TATA") {
  s <- replicate(n, rand_seq(L))
  y <- rep(c(1, -1), each = n / 2)
  for (i in which(y == 1)) {                       # plant the motif in class +1
    pos <- sample(1:(L - nchar(motif) + 1), 1)
    substr(s[i], pos, pos + nchar(motif) - 1) <- motif
  }
  list(x = as.list(s), y = factor(y))
}
train <- make_strings(200)
test  <- make_strings(400)

err <- c()
ssk <- function(s, t, n, lam) {
  s <- strsplit(s, "")[[1]]; t <- strsplit(t, "")[[1]]
  S <- length(s); Tl <- length(t)
  Kp <- array(0, c(n, S + 1, Tl + 1))               # Kp[i+1, a+1, b+1] = K'_i(s[1:a], t[1:b])
  Kp[1, , ] <- 1                                    # K'_0 = 1
  for (i in seq_len(n - 1)) for (a in i:S) {
    Kpp <- 0                                        
    for (b in i:Tl) {
      Kpp <- lam * Kpp + (s[a] == t[b]) * lam^2 * Kp[i, a, b]
      Kp[i + 1, a + 1, b + 1] <- lam * Kp[i + 1, a, b + 1] + Kpp
    }
  }
  k <- 0                                            # K_n = sum over matching last characters
  for (a in n:S) for (b in n:Tl) if (s[a] == t[b]) k <- k + lam^2 * Kp[n, a, b]
  k
}
ssk_norm <- function(s, t, n, lam) ssk(s, t, n, lam) / sqrt(ssk(s, s, n, lam) * ssk(t, t, n, lam))

err <- c()
for (p in 1:6) {
  kp  <- stringdot(type = "spectrum", length = p, normalized = TRUE)
  fit <- ksvm(train$x, train$y, kernel = kp, type = "C-svc", C = 1)
  err[paste0("p=", p)] <- mean(predict(fit, test$x) != test$y)
}
print(round(100 * err, 1))




## Weisfeiler-Lehman subtree features (all initial labels equal)
wl_features <- function(G, H) {
  lab  <- lapply(G, function(A) rep("1", nrow(A)))
  feat <- lapply(lab, table)
  for (h in seq_len(H)) {
    lab <- mapply(function(A, l) sapply(seq_along(l), function(v)
      paste0(l[v], "|", paste(sort(l[A[v, ] == 1]), collapse = ","))),
      G, lab, SIMPLIFY = FALSE)
    feat <- mapply(function(f, l) c(f, table(l)), feat, lab, SIMPLIFY = FALSE)
  }
  feat
}
wl_gram <- function(feat) {
  keys <- unique(unlist(lapply(feat, names)))
  Phi  <- do.call(rbind, lapply(feat, function(f) {
    v <- setNames(rep(0, length(keys)), keys); v[names(f)] <- f; v }))
  K <- Phi %*% t(Phi)
  K / sqrt(outer(diag(K), diag(K)))                 # normalised kernel
}

data  <- make_graphs(300)
idx   <- sample(300); data$G <- data$G[idx]; data$y <- data$y[idx]   # shuffle
itr   <- 1:150; ite <- 151:300                     # 150 train / 150 test
errG <- c()
for (H in 0:3) {
  K   <- wl_gram(wl_features(data$G, H))
  fit <- ksvm(as.kernelMatrix(K[itr, itr]), data$y[itr], type = "C-svc", C = 1)
  Kte <- as.kernelMatrix(K[ite, itr][, SVindex(fit), drop = FALSE])
  errG[paste0("H=", H)] <- mean(predict(fit, Kte) != data$y[ite])
}
print(round(100 * errG, 1))

