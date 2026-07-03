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


R <- 0.5^toeplitz(0:9)
lambda <- eigen(R)$values
e <- 10
v <- 2 * sum(diag(R %*% R))
shape <- e^2 / v
scale <- v / e
t <- seq(0, 1 / 4, length.out = 100)
plot(t, sapply(t, function(x) gamma_C(x, shape, scale)), type = "l")
lines(t, sapply(t, function(x) exact_C(x, lambda)), col = "red")

plot(t, sapply(t, function(x) gamma_C_deriv(x, 1, shape, scale)), type = "l")
lines(t, sapply(t, function(x) exact_C_deriv(x, 1, lambda)), col = "red")

plot(t, sapply(t, function(x) gamma_C_deriv(x, 2, shape, scale)), type = "l")
lines(t, sapply(t, function(x) exact_C_deriv(x, 2, lambda)), col = "red")

plot(t, sapply(t, function(x) gamma_C_deriv(x, 3, shape, scale)), type = "l")
lines(t, sapply(t, function(x) exact_C_deriv(x, 3, lambda)), col = "red")
