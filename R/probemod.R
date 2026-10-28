# Tom Curran's copy of the probemod package (version 0.2; thomcurran/PB130,
# Packages/probemod_0.2.tar.gz), the four functions the AT5 deck uses, copied
# unchanged. The package is a source tarball and does not load in webR, so the
# live decks source this file instead. In RStudio: library(probemod).
# Note: pickapoint() and jn() stop with "argument is of length zero" on an lm()
# model (they read model$family, which only glm() models have), so the deck
# fits the moderation models with glm().

pickapoint <- function (model, dv, iv, mod, points, method = "meansd", alpha = 0.05, 
    yas = "none") 
{
    qrange <- c(0.1, 0.25, 0.5, 0.75, 0.9)
    papret <- list()
    if (!is.character(dv) || !is.character(iv) || !is.character(mod)) {
        stop("params dv/iv/mod incorrectly specified")
    }
    if (!missing(points)) {
        if (!is(points, "list")) {
            stop("param points has to be a list")
        }
    }
    else {
        points <- list()
    }
    if (!(method == "meansd" || method == "percentiles")) {
        stop("param method has to be either \"meansd\" or \"percentiles\"")
    }
    if (!is.numeric(alpha)) {
        stop("param alpha has to be numeric")
    }
    if (is(model, "list")) {
        if (is.null(model$coefficients)) {
            stop("list model does not contain 'coefficients'")
        }
        else {
            beta.hat <- model$coefficients
        }
        if (is.null(model$vcov)) {
            stop("list model does not contain 'vcov'")
        }
        else {
            cov <- model$vcov
        }
    }
    else if (is(model, "glm") & (model$family$link == "log" | model$family$link == 
        "logit")) {
        beta.hat <- coef(model)
        cov <- vcov(model)
        papret$link <- model$family$link
    }
    else if (is(model, "lm")) {
        beta.hat <- coef(model)
        cov <- vcov(model)
    }
    else {
        stop("this method currently supports only the lm, glm(link == log or logit) & custom list objects")
    }
    if (missing(yas)) {
        papret$yas <- "none"
    }
    else {
        if (yas == "ratio") {
            papret$yas <- yas
            papret$sline <- 1
        }
        else if (yas == "prob" | yas == "probability") {
            papret$yas <- "prob"
            papret$sline <- 0.5
        }
        else if (yas == "percent" | yas == "percentage") {
            papret$yas <- "percent"
            papret$sline <- 0
        }
        else {
            stop("only 'ratio' or 'prob' ('probability') or 'percent' ('percentage') is supported in the current version")
        }
    }
    yasfunc <- function(pap, value) {
        if (pap$yas == "ratio") 
            return(exp(value))
        else if (pap$yas == "prob") 
            return(exp(value)/(1 + exp(value)))
        else if (pap$yas == "percent") 
            return(100 * (exp(value) - 1))
        else return(value)
    }
    data <- model$model
    papret$method <- method
    papret$iv <- iv
    papret$dv <- dv
    papret$mod <- mod
    df <- nrow(data) - (length(beta.hat) + 1)
    tcrit <- qt(p = alpha/2, df = df, lower.tail = FALSE)
    modpprefvals <- vector("list")
    modppmatrix <- vector("list")
    interactionterms <- vector()
    for (i in 1:length(mod)) {
        if (length(points[[mod[i]]]) > 0) {
            modpprefvals[[mod[i]]] <- points[[mod[i]]]
        }
        else if (length(unique(data[[mod[i]]])) == 2) {
            modpprefvals[[mod[i]]] <- unique(data[[mod[i]]])
        }
        else if (method == "percentiles") {
            modpprefvals[[mod[i]]] <- quantile(data[[mod[i]]], qrange)
        }
        else {
            modpprefvals[[mod[i]]] <- c(mean(data[[mod[i]]]) - sd(data[[mod[i]]]), 
                mean(data[[mod[i]]]), mean(data[[mod[i]]]) + sd(data[[mod[i]]]))
        }
        modppmatrix[[mod[i]]] <- c(1:length(modpprefvals[[mod[i]]]))
        interactionterms <- c(interactionterms, paste(papret$iv, papret$mod[i], 
            sep = ":"))
    }
    modpp <- expand.grid(modppmatrix)
    modvals <- vector()
    for (i in 1:ncol(modpp)) {
        modvals <- cbind(modvals, modpprefvals[[i]][modpp[, i]])
    }
    papret$outcome <- vector()
    for (i in 1:nrow(modvals)) {
        cy <- beta.hat[papret$iv]
        cyse <- cov[papret$iv, papret$iv]
        for (j in 1:ncol(modvals)) {
            cy <- cy + (beta.hat[interactionterms[j]] * modvals[i, j])
            cyse <- cyse + (modvals[i, j]^2 * cov[interactionterms[j], 
                interactionterms[j]] + 2 * modvals[i, j] * cov[papret$iv, 
                interactionterms[j]])
        }
        cyse <- sqrt(cyse)
        culci <- cy + tcrit * cyse
        cllci <- cy - tcrit * cyse
        ct <- cy/cyse
        if (papret$yas != "none") {
            cy <- yasfunc(papret, cy)
            cyse <- sqrt(cy^2 * cyse)
            culci <- yasfunc(papret, culci)
            cllci <- yasfunc(papret, cllci)
        }
        cp <- 2 * pt(-abs(ct), df = df)
        papret$outcome <- rbind(papret$outcome, c(modvals[i, ], cy, cyse, 
            ct, cp, cllci, culci))
    }
    colnames(papret$outcome) <- c(mod, "Effect", "SE", "t", "p", "llci", 
        "ulci")
    rownames(papret$outcome) <- rep("", nrow(papret$outcome))
    papret$call <- match.call()
    class(papret) <- "pickapoint"
    papret
}

print.pickapoint <- function (x, ...) 
{
    cat("Call:\n")
    print(x$call)
    cat("Conditional effects of ", x$iv, " on ", x$dv, " at values of ", 
        paste(x$mod, sep = ","), "\n")
    print(x$outcome)
    if (x$method == "percentiles") {
        cat("\nValues for quantitative moderators are 10th, 25th, 50th, 75th, and 90th percentiles\n")
    }
    else if (x$method == "meansd") {
        cat("\nValues for quantitative moderators are the mean and plus/minus one SD from the mean\n")
    }
    cat("Values for dichotomous moderators are the two values of the moderator")
}

jn <- function (model, dv, iv, mod, mrange, alpha = 0.05, yas = "none") 
{
    jnret <- list()
    if (!is.character(dv) || !is.character(iv) || !is.character(mod)) {
        stop("params dv/iv/mod incorrectly specified")
    }
    if (!is.numeric(alpha)) {
        stop("param alpha has to be numeric")
    }
    if (is(model, "list")) {
        if (is.null(model$coefficients)) {
            stop("list model does not contain 'coefficients'")
        }
        else {
            beta.hat <- model$coefficients
        }
        if (is.null(model$vcov)) {
            stop("list model does not contain 'vcov'")
        }
        else {
            cov <- model$vcov
        }
    }
    else if (is(model, "glm") & (model$family$link == "log" || model$family$link == 
        "logit")) {
        beta.hat <- coef(model)
        cov <- vcov(model)
        jnret$link <- model$family$link
    }
    else if (is(model, "lm")) {
        beta.hat <- coef(model)
        cov <- vcov(model)
    }
    else {
        stop("this method currently supports only the lm, glm(yas == log or logit) & custom list objects")
    }
    jnret$plot <- list()
    jnret$plot$sline <- 0
    if (missing(yas)) {
        jnret$yas <- "none"
    }
    else {
        if (yas == "ratio") {
            jnret$yas <- yas
            jnret$plot$sline <- 1
        }
        else if (yas == "prob" | yas == "probability") {
            jnret$yas <- "prob"
            jnret$plot$sline <- 0.5
        }
        else if (yas == "percentage" | yas == "percent") {
            jnret$yas <- "percent"
            jnret$plot$sline <- 0
        }
        else {
            stop("only 'ratio' or 'prob' ('probability') or 'percent' ('percentage') is supported in the current version")
        }
    }
    yasfunc <- function(jn, value) {
        if (jn$yas == "ratio") 
            return(exp(value))
        else if (jn$yas == "prob") 
            return(exp(value)/(1 + exp(value)))
        else if (jn$yas == "percent") 
            return(100 * (exp(value) - 1))
        else return(value)
    }
    data <- model$model
    jnret$iv <- iv
    jnret$dv <- dv
    jnret$mod <- mod
    jnret$n <- nrow(model$model)
    df <- nrow(data) - (length(beta.hat) + 1)
    tcrit <- qt(p = alpha/2, df = df, lower.tail = FALSE)
    if (length(jnret$mod) > 1) {
        jnret$error <- "The current version supports only one moderator"
    }
    else {
        interactionterm <- paste(jnret$iv, jnret$mod, sep = ":")
        jna <- tcrit^2 * cov[interactionterm, interactionterm] - beta.hat[interactionterm]^2
        jnb <- 2 * (tcrit^2 * cov[jnret$iv, interactionterm] - beta.hat[iv] * 
            beta.hat[interactionterm])
        jnc <- tcrit^2 * cov[jnret$iv, jnret$iv] - beta.hat[iv]^2
        jnret$plot$summary <- list()
        jnret$plot$summary$upper <- list()
        jnret$plot$summary$lower <- list()
        rs <- c((-jnb - sqrt(jnb^2 - 4 * jna * jnc))/(2 * jna), (-jnb + 
            sqrt(jnb^2 - 4 * jna * jnc))/(2 * jna))
        jnret$plot$summary$upper$x <- max(rs)
        jnret$plot$summary$upper$y <- beta.hat[jnret$iv] + beta.hat[interactionterm] * 
            jnret$plot$summary$upper$x
        jnret$plot$summary$upper$se <- sqrt(cov[jnret$iv, jnret$iv] + jnret$plot$summary$upper$x^2 * 
            cov[interactionterm, interactionterm] + 2 * jnret$plot$summary$upper$x * 
            cov[jnret$iv, interactionterm])
        jnret$plot$summary$upper$t <- jnret$plot$summary$upper$y/jnret$plot$summary$upper$se
        jnret$plot$summary$upper$p <- round(2 * pt(-abs(jnret$plot$summary$upper$t), 
            df = df), digits = 4)
        jnret$plot$summary$upper$llci <- jnret$plot$summary$upper$y - tcrit * 
            jnret$plot$summary$upper$se
        jnret$plot$summary$upper$ulci <- jnret$plot$summary$upper$y + tcrit * 
            jnret$plot$summary$upper$se
        jnret$plot$summary$lower$x <- min(rs)
        jnret$plot$summary$lower$y <- beta.hat[jnret$iv] + beta.hat[interactionterm] * 
            jnret$plot$summary$lower$x
        jnret$plot$summary$lower$se <- sqrt(cov[jnret$iv, jnret$iv] + jnret$plot$summary$lower$x^2 * 
            cov[interactionterm, interactionterm] + 2 * jnret$plot$summary$lower$x * 
            cov[jnret$iv, interactionterm])
        jnret$plot$summary$lower$t <- jnret$plot$summary$lower$y/jnret$plot$summary$lower$se
        jnret$plot$summary$lower$p <- round(2 * pt(-abs(jnret$plot$summary$lower$t), 
            df = df), digits = 4)
        jnret$plot$summary$lower$llci <- jnret$plot$summary$lower$y - tcrit * 
            jnret$plot$summary$lower$se
        jnret$plot$summary$lower$ulci <- jnret$plot$summary$lower$y + tcrit * 
            jnret$plot$summary$lower$se
        if (jnret$yas != "none") {
            jnret$plot$summary$upper$llci <- yasfunc(jnret, jnret$plot$summary$upper$llci)
            jnret$plot$summary$upper$ulci <- yasfunc(jnret, jnret$plot$summary$upper$ulci)
            jnret$plot$summary$upper$y <- yasfunc(jnret, jnret$plot$summary$upper$y)
            jnret$plot$summary$upper$se <- sqrt(jnret$plot$summary$upper$y^2 * 
                jnret$plot$summary$upper$se)
            jnret$plot$summary$lower$llci <- yasfunc(jnret, jnret$plot$summary$lower$llci)
            jnret$plot$summary$lower$ulci <- yasfunc(jnret, jnret$plot$summary$lower$ulci)
            jnret$plot$summary$lower$y <- yasfunc(jnret, jnret$plot$summary$lower$y)
            jnret$plot$summary$lower$se <- sqrt(jnret$plot$summary$lower$y^2 * 
                jnret$plot$summary$lower$se)
        }
        if (jnret$plot$summary$upper$x > max(data[[jnret$mod]]) & jnret$plot$summary$lower$x < 
            min(data[[jnret$mod]])) {
            warning("Conditional effects beyond the range of moderator values")
        }
        jnret$printsummary <- list()
        jnret$printsummary$x <- seq(min(data[[jnret$mod]]):max(data[[jnret$mod]]))
        jnret$printsummary$y <- beta.hat[jnret$iv] + beta.hat[interactionterm] * 
            jnret$printsummary$x
        jnret$printsummary$se <- sqrt(cov[jnret$iv, jnret$iv] + jnret$printsummary$x^2 * 
            cov[interactionterm, interactionterm] + 2 * jnret$printsummary$x * 
            cov[jnret$iv, interactionterm])
        jnret$printsummary$llci <- jnret$printsummary$y - tcrit * jnret$printsummary$se
        jnret$printsummary$ulci <- jnret$printsummary$y + tcrit * jnret$printsummary$se
        jnret$printsummary$t <- jnret$printsummary$y/jnret$printsummary$se
        jnret$printsummary$p <- round(2 * pt(-abs(jnret$printsummary$t), 
            df = df), digits = 4)
        if (jnret$yas != "none") {
            jnret$printsummary$ulci <- yasfunc(jnret, jnret$printsummary$ulci)
            jnret$printsummary$llci <- yasfunc(jnret, jnret$printsummary$llci)
            jnret$printsummary$y <- yasfunc(jnret, jnret$printsummary$y)
            jnret$printsummary$se <- sqrt(jnret$printsummary$y^2 * jnret$printsummary$se)
        }
        jnret$plot$data <- list()
        if (missing(mrange)) {
            jnret$plot$data$x <- seq(min(data[[jnret$mod]]), max(data[[jnret$mod]]), 
                length.out = 1000)
        }
        else {
            jnret$plot$data$x <- seq(min(mrange), max(mrange), length.out = 1000)
        }
        jnret$plot$data$y <- beta.hat[jnret$iv] + beta.hat[interactionterm] * 
            jnret$plot$data$x
        jnret$plot$data$se <- sqrt(cov[jnret$iv, jnret$iv] + jnret$plot$data$x^2 * 
            cov[interactionterm, interactionterm] + 2 * jnret$plot$data$x * 
            cov[jnret$iv, interactionterm])
        jnret$plot$data$llci <- jnret$plot$data$y - tcrit * jnret$plot$data$se
        jnret$plot$data$ulci <- jnret$plot$data$y + tcrit * jnret$plot$data$se
        if (jnret$yas != "none") {
            jnret$plot$data$llci <- yasfunc(jnret, jnret$plot$data$llci)
            jnret$plot$data$ulci <- yasfunc(jnret, jnret$plot$data$ulci)
            jnret$plot$data$y <- yasfunc(jnret, jnret$plot$data$y)
            jnret$plot$data$se <- sqrt(jnret$plot$data$y^2 * jnret$plot$data$se)
        }
        jnret$plot$signintervals <- vector()
        trackstartpoly <- 0
        trackstartvalpoly <- vector()
        for (i in 1:length(jnret$plot$data$x)) {
            if (jnret$plot$data$ulci[i] >= jnret$plot$sline & jnret$plot$data$llci[i] >= 
                jnret$plot$sline) {
                if (trackstartpoly == 0) {
                  trackstartpoly <- 1
                  trackstartvalpoly <- i
                }
            }
            else if (jnret$plot$data$ulci[i] <= jnret$plot$sline & jnret$plot$data$llci[i] <= 
                jnret$plot$sline) {
                if (trackstartpoly == 0) {
                  trackstartpoly <- 1
                  trackstartvalpoly <- i
                }
            }
            else if (trackstartpoly == 1) {
                trackstartpoly <- 0
                jnret$plot$signintervals <- rbind(jnret$plot$signintervals, 
                  c(trackstartvalpoly, i - 1))
                trackstartvalpoly <- vector()
            }
        }
        if (trackstartpoly == 1) {
            trackstartpoly <- 0
            jnret$plot$signintervals <- rbind(jnret$plot$signintervals, 
                c(trackstartvalpoly, i))
            trackstartvalspoly <- vector()
        }
    }
    jnret$call <- match.call()
    class(jnret) <- "jn"
    jnret
}

print.jn <- function (x, ...) 
{
    cat("Call:\n")
    print(x$call)
    cat("\nConditional effects of ", x$iv, " on ", x$dv, " at values of ", 
        x$mod, "\n")
    showrect <- cbind(round(x$printsummary$x, digits = 4), round(x$printsummary$y, 
        digits = 4), round(x$printsummary$se, digits = 4), round(x$printsummary$t, 
        digits = 4), round(x$printsummary$p, digits = 4), round(x$printsummary$llci, 
        digits = 4), round(x$printsummary$ulci, digits = 4))
    colnames(showrect) <- c(x$mod, "Effect", "se", "t", "p", "llci", "ulci")
    rownames(showrect) <- rep("", nrow(showrect))
    print(showrect)
}
