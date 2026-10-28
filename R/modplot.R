# Tom Curran's modplot package (version 0.1.0; thomcurran/PB130,
# Packages/modplot_0.1.0.tar.gz): jnt() and modplot(). The package is a source
# tarball and does not load in webR, so the live decks source this file instead.
# In RStudio: library(modplot).
# One change from the package: data_frame() (deprecated in tibble 1.1.0, so the
# package prints a warning) is replaced by tibble(), which builds the same table.

jnt <- function (.lm, predictor, moderator, alpha = 0.05) 
{
    require(stringi)
    b1 = coef(.lm)[predictor]
    b3 = coef(.lm)[stri_startswith_fixed(names(coef(.lm)), paste0(predictor, 
        ":")) | stri_endswith_fixed(names(coef(.lm)), paste0(":", predictor))]
    se_b1 = coef(summary(.lm))[predictor, 2]
    se_b3 = coef(summary(.lm))[stri_startswith_fixed(names(coef(.lm)), 
        paste0(predictor, ":")) | stri_endswith_fixed(names(coef(.lm)), 
        paste0(":", predictor)), 2]
    COV_b1b3 = vcov(.lm)[predictor, stri_startswith_fixed(names(coef(.lm)), 
        paste0(predictor, ":")) | stri_endswith_fixed(names(coef(.lm)), 
        paste0(":", predictor))]
    t_crit = qt(1 - alpha/2, .lm$df.residual)
    a = t_crit^2 * se_b3^2 - b3^2
    b = 2 * (t_crit^2 * COV_b1b3 - b1 * b3)
    c = t_crit^2 * se_b1^2 - b1^2
    jn = c((-b - sqrt(b^2 - 4 * a * c))/(2 * a), (-b + sqrt(b^2 - 4 * a * 
        c))/(2 * a))
    JN = sort(unname(jn))
    JN = JN[JN >= min(.lm$model[, moderator]) & JN <= max(.lm$model[, moderator])]
    JN
}

modplot <- function (.lm, predictor, moderator, alpha = 0.05, jn = F) 
{
    require(dplyr)
    require(ggplot2)
    theme_set(theme_classic())
    require(stringi)
    .data = tibble(b1 = coef(.lm)[predictor], b3 = coef(.lm)[stri_startswith_fixed(names(coef(.lm)), 
        paste0(predictor, ":")) | stri_endswith_fixed(names(coef(.lm)), 
        paste0(":", predictor))], Z = quantile(.lm$model[, moderator], 
        seq(0, 1, 0.01)), theta = b1 + Z * b3, se_b1 = coef(summary(.lm))[predictor, 
        2], COV_b1b3 = vcov(.lm)[predictor, stri_startswith_fixed(names(coef(.lm)), 
        paste0(predictor, ":")) | stri_endswith_fixed(names(coef(.lm)), 
        paste0(":", predictor))], se_b3 = coef(summary(.lm))[stri_startswith_fixed(names(coef(.lm)), 
        paste0(predictor, ":")) | stri_endswith_fixed(names(coef(.lm)), 
        paste0(":", predictor)), 2], se_theta = sqrt(se_b1^2 + 2 * Z * 
        COV_b1b3 + Z^2 * se_b3^2), ci.lo_theta = theta + qt(alpha/2, .lm$df.residual) * 
        se_theta, ci.hi_theta = theta + qt(1 - alpha/2, .lm$df.residual) * 
        se_theta)
    if (jn) {
        JN = jnt(.lm = .lm, predictor = predictor, moderator = moderator, 
            alpha = alpha)
        JN_lines = geom_vline(xintercept = JN, linetype = 2)
        JN_regions = ifelse(length(JN) == 0, "no significance regions", 
            paste(round(JN, 2), collapse = "; "))
        Xlab = paste0(moderator, " (JN Significance Regions: ", JN_regions, 
            ")")
    }
    else {
        Xlab = moderator
        JN_lines = NULL
    }
    .data %>% ggplot(aes(Z, theta, ymin = ci.lo_theta, ymax = ci.hi_theta)) + 
        geom_ribbon(alpha = 0.2) + geom_line() + ggtitle(paste("Conditional Effect of", 
        predictor, "as function of", moderator)) + geom_hline(yintercept = 0, 
        linetype = 2) + labs(x = Xlab, y = expression(theta)) + JN_lines
}
