# ============================================================
# Original covariance-informed random-effects Q-minimization
#
# Source: Step16C production RStudio command history.
# Recovered functions:
#   make_objective()
#   get_ivw()
#   minimise_Q()
#   fit_qmin()
#
# Missing closing parentheses restored during code recovery.
# Mathematical expressions and optimization settings retained.
#
# This implementation uses archived reference coefficients
# as one of the optimization starting values.
# Numerical equivalence has not been independently retested.
# ============================================================

make_objective <- function(dat, tau2 = 0) {
X <- dat$BX
y <- as.numeric(dat$BY)
yvar <- as.numeric(dat$BYSE)^2
n <- nrow(X)
k <- ncol(X)
Sflat <- t(vapply(
dat$gencov,
function(S) {
as.numeric(S)
},
numeric(k * k)
))
evaluate <- function(b) {
b <- as.numeric(b)
residual <- y - as.numeric(X %*% b)
exposure_variance <- as.numeric(
Sflat %*% as.numeric(tcrossprod(b))
)
variance <-
yvar + exposure_variance + tau2
if (
any(!is.finite(variance)) ||
any(variance <= 0)
) {
return(list(
value = Inf,
gradient = rep(NA_real_, k)
))
}
Sb <- matrix(
0,
nrow = n,
ncol = k
)
for (j in seq_len(k)) {
idx <- j + (seq_len(k) - 1L) * k
Sb[, j] <- as.numeric(
Sflat[, idx, drop = FALSE] %*% b
)
}
Q <- sum(residual^2 / variance)
gradient <-
-2 * as.numeric(
crossprod(
X,
residual / variance
)
) -
2 * as.numeric(
crossprod(
Sb,
residual^2 / variance^2
)
)
list(
value = Q,
gradient = gradient
)
}
list(
fn = function(b) {
evaluate(b)$value
},
gr = function(b) {
evaluate(b)$gradient
}
)
}
# ========================================================
# 4. CONVENTIONAL IVW STARTING VALUES
# ========================================================
get_ivw <- function(dat) {
Xw <- dat$BX / dat$BYSE
yw <- dat$BY / dat$BYSE
as.numeric(
solve(
crossprod(Xw),
crossprod(Xw, yw)
)
)
}
# ========================================================
# 5. MULTISTART Q MINIMIZATION
# ========================================================
minimise_Q <- function(
dat,
tau2,
ref,
warm = NULL
) {
objective <- make_objective(
dat,
tau2
)
ivw <- get_ivw(dat)
k <- length(ivw)
starts <- list(
IVW = ivw,
Zero = rep(0, k),
Double_IVW = 2 * ivw,
Negative_IVW = -ivw,
Reference = ref
)
if (!is.null(warm)) {
starts$Warm <- warm
}
fits <- lapply(
starts,
function(start) {
tryCatch(
optim(
par = start,
fn = objective$fn,
gr = objective$gr,
method = "BFGS",
control = list(
maxit = 2000,
reltol = 1e-12
)
),
error = function(e) {
NULL
}
)
}
)
valid <- vapply(
fits,
function(fit) {
!is.null(fit) &&
fit$convergence == 0 &&
is.finite(fit$value) &&
all(is.finite(fit$par))
},
logical(1)
)
if (!any(valid)) {
stop(
"No converged finite Q-minimization solution."
)
}
valid_fits <- fits[valid]
values <- vapply(
valid_fits,
function(fit) {
fit$value
},
numeric(1)
)
best <- valid_fits[[
which.min(values)
]]
gradient <- objective$gr(best$par)
list(
beta = as.numeric(best$par),
Q = best$value,
convergence = best$convergence,
successful_starts = sum(valid),
objective_range =
max(values) - min(values),
gradient_scaled =
max(abs(gradient)) /
max(1, abs(best$value))
)
}
# ========================================================
# 6. RANDOM-EFFECTS QMIN
# ========================================================
fit_qmin <- function(dat, ref) {
n <- nrow(dat$BX)
k <- ncol(dat$BX)
target <- n - k
stopifnot(
target > 0,
qr(dat$BX)$rank == k
)
q0 <- minimise_Q(
dat = dat,
tau2 = 0,
ref = ref
)
if (q0$Q <= target) {
tau2 <- 0
final <- q0
} else {
scale <- median(dat$BYSE^2)
root_function <- function(z) {
fit <- minimise_Q(
dat = dat,
tau2 = z * scale,
ref = ref,
warm = q0$beta
)
fit$Q - target
}
upper <- 1
upper_value <- root_function(upper)
iterations <- 0L
while (
upper_value > 0 &&
iterations < 12L
) {
upper <- upper * 10
upper_value <-
root_function(upper)
iterations <- iterations + 1L
}
if (
!is.finite(upper_value) ||
upper_value > 0
) {
stop(
"Unable to bracket heterogeneity parameter."
)
}
solution <- uniroot(
root_function,
interval = c(0, upper),
tol = 1e-10,
maxiter = 200
)
tau2 <- solution$root * scale
final <- minimise_Q(
dat = dat,
tau2 = tau2,
ref = ref,
warm = q0$beta
)
}
target_error <- if (tau2 > 0) {
abs(final$Q - target)
} else {
max(0, final$Q - target)
}
flags <- character()
if (target_error > 1e-4) {
flags <- c(
flags,
"Q target not satisfied"
)
}
if (
!is.finite(final$gradient_scaled) ||
final$gradient_scaled > 1e-4
) {
flags <- c(
flags,
"Stationarity warning"
)
}
if (final$objective_range > 1e-4) {
flags <- c(
flags,
"Multistart disagreement"
)
}
if (max(abs(final$beta)) > 5) {
flags <- c(
flags,
"Large coefficient"
)
}
if (final$successful_starts < 2) {
flags <- c(
flags,
"Insufficient converged starts"
)
}
list(
beta = final$beta,
beta_no_heterogeneity = q0$beta,
tau2 = tau2,
Q_min = q0$Q,
Q_adjusted = final$Q,
Q_df = target,
Q_p = pchisq(
q0$Q,
target,
lower.tail = FALSE
),
target_error = target_error,
gradient_scaled =
final$gradient_scaled,
objective_range =
final$objective_range,
successful_starts =
final$successful_starts,
status = if (length(flags) == 0) {
"OK"
} else {
"WARNING"
},
message = paste(
flags,
collapse = "; "
)
)
}
# ========================================================
