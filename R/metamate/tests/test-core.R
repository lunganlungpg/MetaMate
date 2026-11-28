library(metamate)
# 1. even cycle is connected but NOT estimable; adding a chord fixes it
cyc <- mm_design(1:8, c(2:8, 1), rep(1, 8))
stopifnot(!mm_estimability(cyc, 8, 1)$estimable)
ch <- mm_design(c(1:7, 1), c(2:8, 3), rep(1, 8))
stopifnot(mm_estimability(ch, 8, 1)$estimable)
# 2. two disconnected triangles-with-tails are still estimable
two <- mm_design(c(1, 2, 1, 3, 5, 6, 5, 7), c(2, 3, 3, 4, 6, 7, 7, 8), rep(1, 8))
e <- mm_estimability(two, 8, 1)
stopifnot(e$estimable, !e$connected)
# 3. Phi matches the Python implementation for the partial diallel
pd <- mm_spread(mm_partial_diallel(8, 3), 3, 2)
v <- mm_phi(pd, 8, 3, mm_scenario(c(1, 1, 1), 0.5, 1, 0.5))
stopifnot(abs(v - 0.6178140) < 1e-5)
# 4. Phi is monotone in residual variance (Proposition 1)
v2 <- mm_phi(pd, 8, 3, mm_scenario(c(1, 1, 2), 0.5, 1, 0.5))
stopifnot(v2 >= v)
cat("all metamate tests passed\n")
