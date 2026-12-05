# Specificity of the population flag: the test, and the power it had.
#
# This file exists because docs/feasibility.md, README.md and MEMO.md carried a
# Fisher p of 0.406 in five places. That figure is not reproducible from the
# counts in feasibility §13 and was wrong; the correct two-sided value is
# 0.657. A headline number for the central unresolved claim must be
# recomputable, so it is computed here rather than quoted from a transcript.
#
# Counts are fixed by docs/feasibility.md §13 (flag = junction-only match with
# union K >= 10, pre-registered):
#   non-reactive  24 of 67 flagged
#   reactive       1 of  6 flagged
# Labels are Scheper et al. Nat Med 2019 CD137 induction against autologous
# tumour, which is experimental and not derived from database matching.
#
# Usage: Rscript tools/specificity_power.R

K_NR <- 24L; N_NR <- 67L
K_R  <- 1L;  N_R  <- 6L

m <- matrix(c(K_NR, N_NR - K_NR, K_R, N_R - K_R), nrow = 2,
            dimnames = list(flag = c("flagged", "not"),
                            label = c("non_reactive", "reactive")))
cat("contingency table (docs/feasibility.md section 13):\n")
print(m)
cat(sprintf("\nflag rate: non-reactive %.1f%%, reactive %.1f%%\n",
            100 * K_NR / N_NR, 100 * K_R / N_R))

ft <- fisher.test(m)
cat(sprintf("\nFisher exact, two-sided: p = %.4f\n", ft$p.value))
cat(sprintf("Fisher exact, one-sided (greater): p = %.4f\n",
            fisher.test(m, alternative = "greater")$p.value))

# Independent recomputation from the hypergeometric distribution, because
# trusting one implementation of the number that was already wrong once is not
# a check. X = flagged among the reactive chains.
K <- K_NR + K_R
N <- N_NR + N_R
ks <- 0:min(K, N_R)
pk <- choose(N_R, ks) * choose(N_NR, K - ks) / choose(N, K)
stopifnot(abs(sum(pk) - 1) < 1e-9)
two_sided <- sum(pk[pk <= pk[ks == K_R] + 1e-12])
cat(sprintf("hypergeometric recomputation:    p = %.4f\n", two_sided))
stopifnot(abs(two_sided - ft$p.value) < 1e-6)
cat("the two agree.\n")

# What the test could have detected. The point is not the p-value but that the
# design had almost no chance of showing a difference that exists.
pw <- power.prop.test(n = N_R, p1 = K_NR / N_NR, p2 = K_R / N_R,
                      sig.level = 0.05)$power
cat(sprintf("\npower of this comparison at the observed rates: %.3f\n", pw))
cat("A p of 0.657 at power 0.108 means 'uninformative', NOT 'no difference'.\n")

cat("\nreactive chains needed per group, two-sided alpha 0.05:\n")
for (p2 in c(K_R / N_R, 0.10, 0.05)) {
  for (power in c(0.80, 0.90)) {
    n <- power.prop.test(p1 = K_NR / N_NR, p2 = p2, sig.level = 0.05,
                         power = power)$n
    cat(sprintf("  if the true reactive rate is %.2f, power %.0f%%: n = %d\n",
                p2, 100 * power, as.integer(ceiling(n))))
  }
}

# The separate K >= 50 observation: 0 of 6 reactive chains. A zero needs a
# bound, not a rate.
cat(sprintf("\n0 of %d reactive at K >= 50: one-sided 95%% upper bound %.1f%%\n",
            N_R, 100 * -expm1(log(0.05) / N_R)))
cat("Scheper supplies 6 reactive chains, so this set cannot reach the n above\n",
    "however it is analysed. Settling specificity needs a different source.\n",
    "docs/feasibility.md section 23 found one: Caushi et al. 2021 supplies 72\n",
    "assay-confirmed reactive and 85 assay-confirmed virus-specific chains\n",
    "(power 0.78), retrievable via tools/fetch_caushi_labels.py. No criterion\n",
    "is registered and no measurement has been run on it.\n",
    sep = "")
