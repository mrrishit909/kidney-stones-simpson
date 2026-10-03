# Steps 2-4: the same analysis for both tables.
#   crude rates -> rates inside each group -> why they disagree (the mix of groups) -> adjusted odds ratios -> rates standardised to one mix.
#   Rscript analyze.R   -> results/{kidney,berkeley}_{rates,strata,mix}.csv and {kidney,berkeley}_tests.json
suppressMessages(library(jsonlite))
set.seed(1)
BOOT <- 10000
Z <- qnorm(0.975)
dir.create("results", showWarnings = FALSE)

# d has one row per arm x stratum: arm, stratum, success, n. Arm 1 is the one whose odds are compared with arm 2.
analyse <- function(d, arms, tag) {
  strata <- unique(d$stratum); K <- length(strata)
  pick <- function(a, col) { r <- d[d$arm == a, ]; r[[col]][match(strata, r$stratum)] }
  s1 <- pick(arms[1], "success"); n1 <- pick(arms[1], "n"); s2 <- pick(arms[2], "success"); n2 <- pick(arms[2], "n")
  wilson <- function(x, n) 100 * prop.test(x, n, correct = FALSE)$conf.int             # Wilson score interval, in percent

  # Step 2: rates, overall ("all") and inside each stratum
  rows <- list()
  for (i in 1:2) {
    s <- list(s1, s2)[[i]]; n <- list(n1, n2)[[i]]
    for (lab in c("all", strata)) {
      x <- if (lab == "all") sum(s) else s[strata == lab]; m <- if (lab == "all") sum(n) else n[strata == lab]; ci <- wilson(x, m)
      rows[[length(rows) + 1]] <- data.frame(arm = arms[i], stratum = lab, n = m, success = x, rate = 100 * x / m, lo = ci[1], hi = ci[2])
    }
  }
  write.csv(do.call(rbind, rows), sprintf("results/%s_rates.csv", tag), row.names = FALSE)
  st <- data.frame(stratum = strata, n1 = n1, rate1 = 100 * s1 / n1, n2 = n2, rate2 = 100 * s2 / n2)
  st$diff_pts <- st$rate1 - st$rate2
  st$fisher_p <- sapply(seq_len(K), function(k) fisher.test(matrix(c(s1[k], n1[k] - s1[k], s2[k], n2[k] - s2[k]), 2, byrow = TRUE))$p.value)
  write.csv(st, sprintf("results/%s_strata.csv", tag), row.names = FALSE)

  # Step 3: why they disagree: how each arm's cases are spread over the strata, and how hard each stratum is
  mix <- rbind(data.frame(arm = arms[1], stratum = strata, n = n1, share_pct = 100 * n1 / sum(n1)),
               data.frame(arm = arms[2], stratum = strata, n = n2, share_pct = 100 * n2 / sum(n2)))
  mix$stratum_rate_pct <- 100 * (s1 + s2)[match(mix$stratum, strata)] / (n1 + n2)[match(mix$stratum, strata)]
  write.csv(mix, sprintf("results/%s_mix.csv", tag), row.names = FALSE)

  # Step 4: odds ratios (arm 1 against arm 2), crude and adjusted for the stratum, and rates standardised to the pooled mix
  a <- sum(s1); b <- sum(n1) - a; c <- sum(s2); dd <- sum(n2) - c
  crude <- matrix(c(a, b, c, dd), 2, byrow = TRUE); or <- a * dd / (b * c); se <- sqrt(1 / a + 1 / b + 1 / c + 1 / dd)
  arr <- array(0, c(2, 2, K)); arr[1, 1, ] <- s1; arr[1, 2, ] <- n1 - s1; arr[2, 1, ] <- s2; arr[2, 2, ] <- n2 - s2
  mh <- mantelhaen.test(arr, correct = FALSE)
  g <- data.frame(arm = factor(d$arm, levels = rev(arms)), stratum = factor(d$stratum, levels = strata), success = d$success, fail = d$n - d$success)
  add <- glm(cbind(success, fail) ~ arm + stratum, family = binomial, data = g)
  full <- glm(cbind(success, fail) ~ arm * stratum, family = binomial, data = g)
  co <- summary(add)$coefficients[paste0("arm", arms[1]), ]
  w <- (n1 + n2) / sum(n1 + n2)
  std1 <- sum(w * s1 / n1); std2 <- sum(w * s2 / n2)
  boot <- replicate(BOOT, sum(w * rbinom(K, n1, s1 / n1) / n1) - sum(w * rbinom(K, n2, s2 / n2) / n2))
  hard <- (s1 + s2) / (n1 + n2) < (sum(s1) + sum(s2)) / sum(n1 + n2)      # strata where success is below the pooled average: the hard ones
  out <- list(arm1 = arms[1], arm2 = arms[2], strata = K, strata_arm1_higher = sum(s1 / n1 > s2 / n2),
              hard_strata = sum(hard), arm1_share_in_hard = 100 * sum(n1[hard]) / sum(n1), arm2_share_in_hard = 100 * sum(n2[hard]) / sum(n2),
              crude_rate1 = 100 * a / sum(n1), crude_rate2 = 100 * c / sum(n2),
              crude_chisq_p = chisq.test(crude, correct = FALSE)$p.value, crude_fisher_p = fisher.test(crude)$p.value,
              crude_or = or, crude_or_lo = exp(log(or) - Z * se), crude_or_hi = exp(log(or) + Z * se),
              mh_or = unname(mh$estimate), mh_or_lo = mh$conf.int[1], mh_or_hi = mh$conf.int[2], mh_p = mh$p.value,
              glm_or = exp(co[["Estimate"]]), glm_or_lo = exp(co[["Estimate"]] - Z * co[["Std. Error"]]), glm_or_hi = exp(co[["Estimate"]] + Z * co[["Std. Error"]]), glm_p = co[["Pr(>|z|)"]],
              interaction_lr_p = anova(add, full, test = "Chisq")[["Pr(>Chi)"]][2],
              std_rate1 = 100 * std1, std_rate2 = 100 * std2, std_diff = 100 * (std1 - std2),
              std_diff_lo = 100 * unname(quantile(boot, 0.025)), std_diff_hi = 100 * unname(quantile(boot, 0.975)))
  write_json(out, sprintf("results/%s_tests.json", tag), auto_unbox = TRUE, pretty = TRUE, digits = NA)
  cat("\n==", tag, "==\n"); print(do.call(rbind, rows)[, c("arm", "stratum", "n", "success", "rate")], row.names = FALSE); print(st, row.names = FALSE); print(mix, row.names = FALSE)
  print(round(unlist(out[-(1:2)]), 4))
}

k <- read.csv("data/kidney_stones.csv")
analyse(data.frame(arm = k$treatment, stratum = k$size, success = k$success, n = k$n), c("A", "B"), "kidney")
b <- read.csv("data/berkeley.csv")
adm <- aggregate(applicants ~ gender + dept, data = b, FUN = sum); adm$success <- b$applicants[b$admit == "Admitted"][match(paste(adm$gender, adm$dept), paste(b$gender[b$admit == "Admitted"], b$dept[b$admit == "Admitted"]))]
analyse(data.frame(arm = adm$gender, stratum = adm$dept, success = adm$success, n = adm$applicants), c("Male", "Female"), "berkeley")
