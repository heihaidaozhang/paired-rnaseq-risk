#' @export
pair_risk <- function(p, y, discoveries, target = c("mean", "next")) {
    target <- match.arg(target)
    if (length(discoveries) != 1L || !is.numeric(discoveries) ||
        !is.finite(discoveries) || discoveries < 0 ||
        discoveries != floor(discoveries)) stop("Invalid discovery count")
    if (discoveries == 0) return(list(status = "empty list", estimate = NA_real_))
    n <- length(p)
    if (!is.numeric(p) || !is.numeric(y) || length(y) != n || n < 2L ||
        any(!is.finite(c(p, y))) || any(c(p, y) < 0 | c(p, y) > 1))
        stop("Supply at least two complete blocks with probabilities in [0,1]")
    calc <- function(p, y) {
        ij <- utils::combn(seq_along(p), 2L)
        i <- ij[1, ]; j <- ij[2, ]
        raw <- ((p[i]-y[j])^2 + (p[j]-y[i])^2)/2
        noise <- (y[i]-y[j])^2/2
        val <- raw-noise
        z <- list(raw=mean(raw), signed=mean(val), variance=mean(noise))
        if (length(p) < 4L) return(z)
        # Incident edge sums avoid constructing a fourth-order product matrix.
        incident <- function(a) {
            sums <- as.numeric(rowsum(c(a,a),c(i,j)))
            sums[i]+sums[j]-2*a
        }
        sb <- incident(raw); su <- incident(val)
        mb <- length(p)
        denom <- choose(mb-2,2)
        uref <- (sum(val)-su-val)/denom
        bref <- (sum(raw)-sb-raw)/denom
        a2 <- mean(raw^2-val^2)
        a1 <- mean(raw*sb-val*su)/(2*(mb-2))
        a0 <- mean(raw*bref-val*uref)
        linear <- 4*(a1-a0)
        quadratic <- 2*(a2-a0)-linear
        constant <- mean(noise*(bref-uref))
        z$coefficient <- c(v2=constant,L=linear,C=quadratic)
        z$gain2 <- mean((raw-uref)^2 - (val-uref)^2)
        z$loss2 <- vapply(list(raw=raw,signed=val,positive=pmax(0,val),
                         half=raw-noise/2,zero=val*0,pilotVariance=(p[i]-p[j])^2/2),
                         function(a) mean((a-uref)^2), numeric(1))
        z
    }
    z <- calc(p,y)
    z$status <- if (n<4L) "point estimates only" else "descriptive comparison"
    z$target <- target
    z$estimate <- if (target=="next") z$raw else z$signed
    z$blocks <- n
    if (n>=4L) {
        k <- 2:(n-2)
        a <- unname(z$coefficient)
        z$curve <- data.frame(k=k,gain=a[1]+a[2]/k+a[3]/(k*(k-1)))
    }
    if (n>=8L) {
        hold <- seq_len(4)
        z$split <- c(prediction=calc(p[hold],y[hold])$gain2,
                     observed=calc(p[-hold],y[-hold])$gain2)
    }
    z
}
