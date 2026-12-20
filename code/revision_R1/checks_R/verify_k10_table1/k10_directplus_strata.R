# DIRECT-PLUS: pooled MED + green-MED values derived from the published sex-by-arm strata
# (Yaskolka Meir 2023 BMC Med Table 1; n: men MED 72, green-MED 78; women MED 9, green-MED 9 = 168; analysed here 167)
n <- c(72,78,9,9); m <- c(31.1,31.1,33.5,30.3); s <- c(3.8,3.8,4.5,3.8)
N <- sum(n); M <- sum(n*m)/N; V <- (sum((n-1)*s^2) + sum(n*(m-M)^2))/(N-1)
cat(sprintf("BMI pooled: mean %.2f SD %.2f n %d\n", M, sqrt(V), N))
dm <- c(8.3,14.1,22.2,0)/100*n; cat("diabetes counts by stratum:", round(dm,2), " total", round(sum(dm)), "of", N, sprintf("= %.1f%%\n", 100*round(sum(dm))/N))
a <- c(51.2,51.0,56.0,49.1); sa <- c(10.0,11.1,13.2,10.1); MA <- sum(n*a)/N
cat(sprintf("age pooled from strata: mean %.2f SD %.2f (deposit, analysed 167: 51.27, 10.74)\n", MA, sqrt((sum((n-1)*sa^2)+sum(n*(a-MA)^2))/(N-1))))
cat(sprintf("women: %d of %d = %.1f%% (deposit, analysed: 18 of 167 = 10.8%%)\n", 18, N, 100*18/N))
# STEP 1 S1 sheet: n and rounding
cat("STEP1 S1 n:", 867+430, " sema SD 10.0457 ->", sprintf("%.1f", 10.0457388112129), " placebo SD ->", sprintf("%.1f", 6.49731315940576), "\n")
# By-Band-Sleeve metabolome Table 1 arithmetic
cat("BBS follow-up participants 369+44 =", 369+44, "; baseline 969+44 =", 969+44, "; Table 1 sample sum =", 969+369+44+44, "(model n = 1398)\n")
cat(sprintf("BBS weighted weight change from Table 1 means: %.1f kg\n", (369*(102.1-130.6)+44*(93.0-125.2))/413))
cat(sprintf("women main baseline: %.1f%%; both groups baseline: %.1f%%\n", 100*(1-250/969), 100*(1-256/1013)))
cat(sprintf("DiOGenes women 291/416 = %.1f%%; CENTRAL 10/120 = %.1f%%; DiRECT 120/292 = %.1f%%; BBS olink 82/118 = %.1f%%; STEP prediabetes 570/1311 = %.1f%%\n", 100*291/416, 100*10/120, 100*120/292, 100*82/118, 100*570/1311))
cat(sprintf("If 'SE': DiOGenes age SD would be %.0f y (n 416); liver BMI SD would be %.0f (n 87)\n", 6.35*sqrt(416), 5.99*sqrt(87)))
cat(sprintf("Vink SEM->SD HOMA-IR: LCD %.1f (n 27), VLCD %.1f (n 26)\n", 0.3*sqrt(27), 0.3*sqrt(26)))
