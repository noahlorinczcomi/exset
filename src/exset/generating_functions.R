# ------------------------------------------------------------------------
# params (output)
PLOT_DIR <- "plots/generating_functions"

# ------------------------------------------------------------------------
# functions
library(pracma)
gamma_C <- function(t, shape, scale) {
    if (t >= 1 / scale) {
        return(NA)
    }
    -shape * log(1 - scale * t)
}

exact_C <- function(t, lambda) {
    if (t >= 1 / (2 * max(lambda))) {
        return(NA)
    }
    -0.5 * sum(log(1 - 2 * t * lambda))
}

gamma_C_deriv <- function(t, order, shape, scale) {
    .f <- function(t) gamma_C(t, shape = shape, scale = scale)
    pracma::fderiv(.f, x = t, n = order)
}

exact_C_deriv <- function(t, order, lambda) {
    .f <- function(t) exact_C(t, lambda = lambda)
    pracma::fderiv(.f, x = t, n = order)
}
# ------------------------------------------------------------------------

if (!dir.exists(PLOT_DIR)) dir.create(PLOT_DIR, recursive = TRUE)


# Generate sythetic data under H0
M <- 10
RHO <- 0.5

R <- RHO^toeplitz(0:(M - 1))
lambda <- eigen(R)$values
v <- 2 * sum(diag(R %*% R))
shape <- M^2 / v
scale <- v / M

# CGFs
t <- seq(0, 1 / 4, length.out = 100)
path_out <- file.path(PLOT_DIR, "CGF.png")
png(path_out, width = 6, height = 4, units = "in", res = 300)
plot(
    t,
    sapply(t, function(x) gamma_C(x, shape, scale)),
    type = "l",
    col = "blue",
    xlab = "t",
    ylab = "CGF"
)
lines(
    t,
    sapply(t, function(x) exact_C(x, lambda)),
    col = "red"
)
legend(
    "topleft",
    legend = c("Gamma CGF", "Exact CGF"),
    col = c("blue", "red"),
    lwd = c(1, 1),
    bty = "n",
    cex = 4 / 5
)
dev.off()

# third derivative of CGFs
t <- seq(0, 1 / 4, length.out = 100)
path_out <- file.path(PLOT_DIR, "CGFd3.png")
png(path_out, width = 6, height = 4, units = "in", res = 300)
plot(
    t,
    sapply(t, function(x) gamma_C_deriv(x, 3, shape, scale)),
    type = "l",
    col = "blue",
    xlab = "t",
    ylab = "3rd derivative of CGF"
)
lines(
    t,
    sapply(t, function(x) exact_C_deriv(x, 3, lambda)),
    col = "red"
)
legend(
    "topleft",
    legend = c("Gamma CGF", "Exact CGF"),
    col = c("blue", "red"),
    lwd = c(1, 1),
    bty = "n",
    cex = 4 / 5
)
dev.off()
