###############################################################################
# Fuzzy Clustering 
###############################################################################

## make sure special symbols are handled in UTF-8
invisible(suppressWarnings(
  if (!l10n_info()$`UTF-8`) for (loc in c("en_US.UTF-8", "C.UTF-8", "English_United States.utf8"))
    if (Sys.setlocale("LC_CTYPE", loc) != "") break))

dir.create("figs", showWarnings = FALSE)
sink("results.txt", split = TRUE)     
  
## Use Cairo PDF if available 
open_pdf <- function(file, width, height) {
  if (capabilities("cairo")) cairo_pdf(file, width = width, height = height)
  else pdf(file, width = width, height = height)
}

blue <- "#2c7fb8"; orange <- "#d95f02"; green <- "#1b9e77"; grey <- "grey35"

###############################################################################
##PART 1. Fuzzy sets and fuzzy logic 
###############################################################################

## trapezoidal membership function mu(x; a, b, c, d)
trap <- function(x, a, b, c, d) pmax(0, pmin((x - a) / (b - a), 1, (d - x) / (d - c)))

##  crisp vs fuzzy set 
open_pdf("figs/fuzzy_sets_en.pdf", width = 7.2, height = 2.9)
par(mfrow = c(1, 2), mar = c(3.4, 3.4, 1.8, 0.6), mgp = c(2.1, 0.6, 0))

h <- seq(150, 210, length.out = 601)
crisp <- as.numeric(h >= 180)
fuzzy <- pmin(1, pmax(0, (h - 165) / (190 - 165)))      # 0 below 165, 1 above 190
plot(h, crisp, type = "n", ylim = c(0, 1.05), xlab = "Height (cm)",
     ylab = "Degree of membership", main = "(a) The set of \"tall\" people",
     cex.main = 0.95, font.main = 1)
lines(h[h < 180], crisp[h < 180], lwd = 2.5, col = grey, lty = 2)
lines(h[h >= 180], crisp[h >= 180], lwd = 2.5, col = grey, lty = 2)
lines(h, fuzzy, lwd = 2.5, col = blue)
points(c(179, 181), c(0, 1), pch = 19, col = grey, cex = 0.8)
segments(179, 0, 179, 0.56, lty = 3, col = orange)
segments(181, 0, 181, 0.64, lty = 3, col = orange)
text(151, 0.1, "crisp (h \u2265 180)", col = grey, cex = 0.75, adj = 0)
text(171, 0.62, "fuzzy", col = blue, cex = 0.8, adj = 1)
text(183, 0.25, "179 vs 181 cm", col = orange, cex = 0.7, adj = 0)

t <- seq(0, 40, length.out = 801)
cold <- trap(t, -10, -5, 10, 22); warm <- trap(t, 10, 20, 22, 30); hot <- trap(t, 22, 32, 45, 50)
plot(t, cold, type = "l", lwd = 2.5, col = blue, ylim = c(0, 1.12),
     xlab = "Temperature (\u00B0C)", ylab = "Degree of membership",
     main = "(b) Linguistic variable \"temperature\"", cex.main = 0.95, font.main = 1)
lines(t, warm, lwd = 2.5, col = green); lines(t, hot, lwd = 2.5, col = orange)
x0 <- 13; uc <- trap(x0, -10, -5, 10, 22); uw <- trap(x0, 10, 20, 22, 30)
segments(x0, 0, x0, max(uc, uw), lty = 2)
segments(x0, uc, -2, uc, lty = 3, col = blue); segments(x0, uw, -2, uw, lty = 3, col = green)
text(x0 + 0.6, 0.06, "13\u00B0C", adj = 0, cex = 0.75)
text(0.2, uc + 0.05, sprintf("%.2f", uc), col = blue, cex = 0.7, adj = 0)
text(0.2, uw + 0.05, sprintf("%.2f", uw), col = green, cex = 0.7, adj = 0)
text(c(4, 21, 36), 1.08, c("cold", "warm", "hot"), col = c(blue, green, orange), cex = 0.85)
dev.off()

cat("== Section 2 ==\n")
cat(sprintf("Tall: mu(179) = %.2f, mu(181) = %.2f\n", (179 - 165) / 25, (181 - 165) / 25))
cat(sprintf("Temperature 13C: cold = %.2f, warm = %.2f\n\n", uc, uw))

## Figure 2: operations on fuzzy sets
open_pdf("figs/fuzzy_ops_en.pdf", width = 7.2, height = 2.7)
par(mfrow = c(1, 2), mar = c(3.2, 3.4, 1.8, 0.6), mgp = c(2.1, 0.6, 0))
x <- seq(0, 10, length.out = 801)
A <- exp(-(x - 3.8)^2 / (2 * 1.1^2)); B <- exp(-(x - 6.2)^2 / (2 * 1.1^2))
plot(x, A, type = "n", ylim = c(0, 1.3), xlab = "x", ylab = "Degree of membership",
     main = "(a) Union and intersection", cex.main = 0.95, font.main = 1)
polygon(c(x, rev(x)), c(pmax(A, B), rep(0, length(x))), col = adjustcolor(blue, 0.15), border = NA)
polygon(c(x, rev(x)), c(pmin(A, B), rep(0, length(x))), col = adjustcolor(orange, 0.55), border = NA)
lines(x, A, lwd = 2, col = grey); lines(x, B, lwd = 2, col = grey, lty = 2)
text(2.3, 0.95, "A", cex = 0.9); text(7.7, 0.95, "B", cex = 0.9)
legend("top", ncol = 2, bty = "n", cex = 0.7,
       fill = c(adjustcolor(blue, 0.15), adjustcolor(orange, 0.55)), border = NA,
       legend = c("A \u222A B = max", "A \u2229 B = min"))

Ac <- 1 - A
plot(x, A, type = "n", ylim = c(0, 1.3), xlab = "x", ylab = "Degree of membership",
     main = "(b) Complement and excluded middle", cex.main = 0.95, font.main = 1)
polygon(c(x, rev(x)), c(pmin(A, Ac), rep(0, length(x))), col = adjustcolor(orange, 0.55), border = NA)
lines(x, A, lwd = 2, col = grey); lines(x, Ac, lwd = 2, col = blue)
text(3.8, 1.07, "A", cex = 0.9)
text(8.6, 1.12, expression(A^c == 1 - A), col = blue, cex = 0.8)
text(5.5, 0.55, expression(A ~ intersect(A^c) != "\u2205"), cex = 0.75, col = orange, adj = 0)
dev.off()

###############################################################################
## Fuzzy c-means
###############################################################################

# Fuzzy c-means (Algorithm 1), Euclidean norm
fcm <- function(X, K, m = 2, max.iter = 500, tol = 1e-6) {
  X <- as.matrix(X); N <- nrow(X)
  U <- matrix(runif(N * K), N, K); U <- U / rowSums(U)       # initial U in M_fK
  sqdist <- function(X, V)                                    # d_nk^2 (N x K)
    pmax(outer(rowSums(X^2), rep(1, nrow(V))) - 2 * X %*% t(V) +
           outer(rep(1, nrow(X)), rowSums(V^2)), 1e-12)
  for (it in 1:max.iter) {
    W  <- U^m
    V  <- (t(W) %*% X) / colSums(W)                           # centres (K x D)
    D2 <- sqdist(X, V)
    P  <- D2^(-1 / (m - 1))
    Unew <- P / rowSums(P)                                    # memberships
    conv <- max(abs(Unew - U)) < tol; U <- Unew
    if (conv) break
  }
  V <- (t(U^m) %*% X) / colSums(U^m); D2 <- sqdist(X, V)      # final centres
  list(U = U, centers = V, J = sum(U^m * D2), iter = it,
       cluster = max.col(U), D2 = D2, m = m)
}

## several random starts, keep the lowest J_m
fcm.best <- function(X, K, m = 2, nstart = 10, seed = 1) {
  set.seed(seed); best <- NULL
  for (s in 1:nstart) {
    f <- fcm(X, K, m)
    if (is.null(best) || f$J < best$J) best <- f
  }
  best
}

#validity indices
PC <- function(U) sum(U^2) / nrow(U)
PE <- function(U) -sum(ifelse(U > 0, U * log(U), 0)) / nrow(U)
XB <- function(f) {
  dv <- as.matrix(dist(f$centers))^2; diag(dv) <- Inf
  sum(f$U^f$m * f$D2) / (nrow(f$U) * min(dv))
}

# adjusted Rand indx
ARI <- function(a, b) {
  tab <- table(a, b); n <- sum(tab)
  sij <- sum(choose(tab, 2)); sa <- sum(choose(rowSums(tab), 2))
  sb <- sum(choose(colSums(tab), 2)); e <- sa * sb / choose(n, 2)
  (sij - e) / (0.5 * (sa + sb) - e)
}

match_centres <- function(C1, C2) apply(C1, 1, function(v) which.min(colSums((t(C2) - v)^2)))

###############################################################################
## PART 3. Role of the fuzzifier (Section 3.5): Figure 3
###############################################################################
open_pdf("figs/perfil_m_en.pdf", width = 6.2, height = 3.0)
par(mar = c(4, 4, 0.6, 0.6), mgp = c(2.3, 0.7, 0))
xs <- seq(-1.5, 2.5, length.out = 801)
d1 <- abs(xs - 0); d2 <- abs(xs - 1)                         # 2 centres, at 0 and 1
ms <- c(1.1, 1.5, 2, 3, 6)
cols <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e")
plot(xs, as.numeric(d1 < d2), type = "s", lwd = 1.5, lty = 2, col = "grey40",
     xlab = expression(x), ylab = expression(u[1](x)), ylim = c(0, 1))
for (i in seq_along(ms)) lines(xs, 1 / (1 + (d1 / d2)^(2 / (ms[i] - 1))), lwd = 2, col = cols[i])
abline(v = c(0, 1), col = "grey80", lty = 3); abline(h = 0.5, col = "grey80", lty = 3)
legend("topright", bty = "n", cex = 0.8, lwd = 2, col = c("grey40", cols),
       lty = c(2, rep(1, 5)), legend = c("k-means", paste("m =", ms)))
dev.off()

###############################################################################
# Synthetic data 
###############################################################################
set.seed(1)
x <- c(rep(.2, 100), rep(.2, 100), rep(.5, 100), rep(.8, 100), rep(.8, 100))
y <- c(rep(.2, 100), rep(.8, 100), rep(.5, 100), rep(.2, 100), rep(.8, 100))
myData <- cbind(X = rnorm(500, x, .075), Y = rnorm(500, y, .075))
truth  <- rep(1:5, each = 100)

f5 <- fcm.best(myData, 5, m = 2)
set.seed(1); km5 <- kmeans(myData, centers = 5, nstart = 10)
umax <- apply(f5$U, 1, max)
mk <- match_centres(f5$centers, km5$centers)

cat("== Section 6.2: synthetic data (K = 5, m = 2) ==\n")
cat("Iterations:", f5$iter, "\n")
cat(sprintf("ARI(FCM, k-means) = %.3f  (points that differ: %d)\n",
            ARI(f5$cluster, km5$cluster),
            sum(f5$cluster != match_centres(km5$centers, f5$centers)[km5$cluster])))
cat(sprintf("ARI(FCM, true groups) = %.3f\n", ARI(f5$cluster, truth)))
cat(sprintf("Max difference FCM vs k-means centres = %.4f\n",
            max(sqrt(rowSums((f5$centers - km5$centers[mk, ])^2)))))
cat(sprintf("%% points with max u < 0.8 = %.1f, with max u < 0.5 = %.1f\n\n",
            100 * mean(umax < 0.8), 100 * mean(umax < 0.5)))

pal <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#e6ab02")
open_pdf("figs/blobs_fcm_en.pdf", width = 7.2, height = 3.5)
par(mfrow = c(1, 2), mar = c(3.2, 3.2, 1.6, 0.6), mgp = c(2, 0.6, 0))
colp <- sapply(seq_len(nrow(myData)), function(i)
  adjustcolor(pal[f5$cluster[i]], alpha.f = max(0.08, (umax[i] - 0.2) / 0.8)))
plot(myData, pch = 19, col = colp, cex = 0.8, xlab = "X", ylab = "Y",
     main = "(a) Maximum membership", cex.main = 0.95, font.main = 1)
points(f5$centers, pch = 4, cex = 1.8, lwd = 2.5)
points(myData[umax < 0.6, , drop = FALSE], pch = 1, cex = 1.3)

kc <- which.min(rowSums((f5$centers - 0.5)^2))
g <- seq(-0.05, 1.05, length.out = 220); G <- as.matrix(expand.grid(g, g))
D2g <- pmax(outer(rowSums(G^2), rep(1, 5)) - 2 * G %*% t(f5$centers) +
              outer(rep(1, nrow(G)), rowSums(f5$centers^2)), 1e-12)
Pg <- D2g^(-1); Ug <- Pg / rowSums(Pg)                       # m = 2
plot(myData, pch = 19, col = "grey75", cex = 0.6, xlab = "X", ylab = "Y",
     main = expression("(b) Contour lines of " * u[k](x) * " (central cluster)"),
     cex.main = 0.95, font.main = 1)
contour(g, g, matrix(Ug[, kc], length(g)), levels = c(0.2, 0.4, 0.6, 0.8, 0.95),
        add = TRUE, col = pal[kc], lwd = 1.5, labcex = 0.7)
points(f5$centers, pch = 4, cex = 1.8, lwd = 2.5)
dev.off()

# effect of m 
cat("== Table 1: effect of m (K = 5) ==\n")
cat(sprintf("%-4s %6s %7s %10s %12s %8s\n", "m", "iter", "PC", "mean.umax", "%umax<0.8", "shift"))
for (m in c(1.1, 1.5, 2, 3, 5)) {
  f <- fcm.best(myData, 5, m = m)
  um <- apply(f$U, 1, max)
  mk <- match_centres(f$centers, km5$centers)
  cat(sprintf("%-4.1f %6d %7.3f %10.3f %12.1f %8.4f\n", m, f$iter, PC(f$U), mean(um),
              100 * mean(um < 0.8), max(sqrt(rowSums((f$centers - km5$centers[mk, ])^2)))))
}

# choice of K 
cat("\n== Table 2 (left): validity indices, synthetic data (m = 2) ==\n")
cat(sprintf("%-3s %7s %7s %7s\n", "K", "PC", "PE", "XB"))
for (K in 2:8) {
  f <- fcm.best(myData, K, m = 2)
  cat(sprintf("%-3d %7.3f %7.3f %7.3f\n", K, PC(f$U), PE(f$U), XB(f)))
}

#Outlier 
fo <- fcm.best(rbind(myData, c(3, 3)), 5, m = 2)
cat("\n== Outlier at (3,3) ==\n")
cat("Memberships of the outlier:", sprintf("%.2f", fo$U[501, ]), "\n\n")

###############################################################################
# iris data set 
###############################################################################

Xi <- scale(as.matrix(iris[, 1:4])); sp <- iris$Species       # standardised variables
fi <- fcm.best(Xi, 3, m = 2, nstart = 20)
set.seed(1); ki <- kmeans(Xi, 3, nstart = 20)
lab <- apply(table(fi$cluster, sp), 1, function(r) names(r)[which.max(r)])
ok  <- lab[fi$cluster] == sp                                  # correctly assigned
ui  <- apply(fi$U, 1, max)

cat("== Section 6.3: iris (K = 3, m = 2) ==\n")
cat(sprintf("ARI(FCM, species) = %.3f   ARI(FCM, k-means) = %.3f\n",
            ARI(fi$cluster, sp), ARI(fi$cluster, ki$cluster)))
print(table(FCM.cluster = fi$cluster, Species = sp))
cat("Correct assignments:", sum(ok), "/ 150\n")
cat(sprintf("Mean max membership: correct = %.2f, misassigned = %.2f (n = %d)\n",
            mean(ui[ok]), mean(ui[!ok]), sum(!ok)))
amb <- ui < 0.6
cat("Points with max u < 0.6:", sum(amb), "; of them misassigned:", sum(amb & !ok), "\n")
cat("  by species:\n"); print(table(sp[amb]))
i42 <- which(sp == "setosa" & amb)
cat("Ambiguous setosa (observation", i42, ") memberships:", sprintf("%.2f", fi$U[i42, ]), "\n")
pc <- prcomp(Xi)
cat(sprintf("Variance explained by PC1-PC2: %.1f %%\n\n", 100 * sum(pc$sdev[1:2]^2) / sum(pc$sdev^2)))

cat("== Table 2 (right): validity indices, iris (m = 2) ==\n")
cat(sprintf("%-3s %7s %7s %7s\n", "K", "PC", "PE", "XB"))
for (K in 2:6) {
  f <- fcm.best(Xi, K, m = 2, nstart = 10)
  cat(sprintf("%-3d %7.3f %7.3f %7.3f\n", K, PC(f$U), PE(f$U), XB(f)))
}


open_pdf("figs/iris_fcm_en.pdf", width = 7.2, height = 3.4)
layout(matrix(1:2, 1), widths = c(1.45, 1))
par(mar = c(3.2, 3.2, 1.6, 0.6), mgp = c(2, 0.6, 0))
Z <- pc$x[, 1:2]
pali <- c("#1b9e77", "#d95f02", "#7570b3")
colsi <- sapply(1:150, function(i) adjustcolor(pali[fi$cluster[i]], alpha.f = max(0.1, (ui[i] - 0.3) / 0.7)))
plot(Z, pch = c(15, 17, 19)[as.integer(sp)], col = colsi, cex = 0.95, ylim = c(-2.8, 4),
     xlab = "PC1", ylab = "PC2", main = "(a) FCM on iris (PCA projection)",
     cex.main = 0.95, font.main = 1)
points(Z[!ok, , drop = FALSE], pch = 4, cex = 1.3, lwd = 1.5)
points(Z[amb, , drop = FALSE], pch = 1, cex = 1.9, col = "grey20")
legend("top", bty = "n", cex = 0.7, pch = c(15, 17, 19, 4, 1), ncol = 3,
       legend = c("setosa", "versicolor", "virginica", "misassigned", "max u < 0.6"))
grp <- factor(ifelse(ok, paste0("correct (", sum(ok), ")"), paste0("wrong (", sum(!ok), ")")))
boxplot(ui ~ grp, col = c("grey85", "grey55"), xlab = "", ylab = expression(max[k] * u[nk]),
        main = "", cex.axis = 0.8)
title("(b) Maximum membership", cex.main = 0.95, font.main = 1)
stripchart(ui ~ grp, vertical = TRUE, method = "jitter", add = TRUE, pch = 16,
           cex = 0.45, col = adjustcolor(1, 0.5))
dev.off()

sink()
cat("\nDone. Figures saved in", normalizePath("figs"), "and results in results.txt\n")

