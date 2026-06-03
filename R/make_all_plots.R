## =====================================================================
## make_all_plots.R  --  ALL manuscript figures in one script.
##
## Produces, in ../figures (or the working dir if that does not exist):
##   rmse.pdf          RMSE by scenario (IVW, RIVW, mixIE, MRCS)
##   power.pdf         power curves + null type-I bars (4 methods)
##   winners_curse.pdf relative bias vs instrument strength (winner's curse)
##   heterogeneity.pdf identifiability limit: bias + spurious activation vs s
##
## DATA SOURCES (read from ../results, ./mrcs_results, or .):
##   main_results.csv         -> rmse.pdf
##   power_all_methods.csv    -> power.pdf
##   winners_curse.csv        -> winners_curse.pdf
##   heterogeneity_sim.csv    -> heterogeneity.pdf
##
## One consistent palette across all four figures. MRCS is dark purple,
## mixIE is green (#43aa8b), throughout. No CARE anywhere.
## Run:  Rscript make_all_plots.R     (or source() in RStudio)
## =====================================================================

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

## Portable PDF device: use cairo_pdf if it actually works, else base pdf().
## (On some macOS R builds cairo_pdf fails with "failed to load cairo DLL";
## base pdf() needs no external library and gives the same vector output.)
open_pdf <- function(file, width, height, pointsize = 11) {
  ok <- FALSE
  if (capabilities("cairo")) {
    ok <- tryCatch({ cairo_pdf(file, width = width, height = height,
                               pointsize = pointsize); TRUE },
                   error = function(e) FALSE,
                   warning = function(w) FALSE)
  }
  if (!ok) pdf(file, width = width, height = height, pointsize = pointsize)
}

## ---- shared palette / style (one place) ------------------------------
## Macaron palette: soft pastel tones. MRCS uses the deepest (mauve) so it
## still reads as the lead method against the lighter pastels.
PAL <- c(IVW   = "#8ecae6",   # powder blue
         RIVW  = "#ffb5a7",   # peach / coral pastel
         mixIE = "#43aa8b",   # green (consistent across all figures)
         MRCS  = "#9d4edd",   # macaron mauve (deepest, the lead)
         `3-sample` = "#cdb4db")  # soft lilac-grey (reference)
LTY <- c(IVW = 3, RIVW = 2, mixIE = 5, MRCS = 1, `3-sample` = 4)
PCH <- c(IVW = 1, RIVW = 2, mixIE = 0, MRCS = 19, `3-sample` = 5)
LWD <- c(IVW = 2.8, RIVW = 2.8, mixIE = 2.8, MRCS = 3.4, `3-sample` = 2.8)

find_csv <- function(name) {
  for (p in c(name, file.path("mrcs_results", name),
              file.path("..", "results", name)))
    if (file.exists(p)) return(p)
  NA_character_
}

## Figure output directory (repo figures/); created if absent.
FIGDIR <- if (dir.exists(file.path("..", "figures"))) file.path("..", "figures") else "."

## =====================================================================
## 1. RMSE bar chart
## =====================================================================
make_rmse <- function(out = file.path(FIGDIR, "rmse.pdf")) {
  ord <- c("S0","P1","P2","P3","P4","P5","P6","P7","P8")
  fb <- list(
    IVW  = c(0.058,0.063,0.120,0.177,0.235,0.294,0.207,0.292,0.017),
    RIVW = c(0.033,0.102,0.167,0.231,0.296,0.362,0.264,0.359,0.041),
    mixIE= c(0.067,0.067,0.090,0.081,0.085,0.100,0.061,0.062,0.083),
    MRCS = c(0.047,0.028,0.026,0.029,0.038,0.058,0.029,0.029,0.061))
  csv <- find_csv("main_results.csv")
  if (!is.na(csv)) {
    m <- read.csv(csv)
    getr <- function(meth) as.numeric(sapply(ord, function(s)
      { v <- m$RMSE[m$Scenario==s & m$Method==meth]; if (length(v)) v else NA }))
    vals <- list(IVW=getr("IVW"), RIVW=getr("RIVW"),
                 mixIE=getr("mixIE"), MRCS=getr("MRCS"))
    if (all(is.na(vals$mixIE))) vals$mixIE <- fb$mixIE
    cat("rmse.pdf: using", csv, "\n")
  } else { vals <- fb; cat("rmse.pdf: using baked-in fallback\n") }

  M <- rbind(IVW=vals$IVW, RIVW=vals$RIVW, mixIE=vals$mixIE, MRCS=vals$MRCS)
  cols <- PAL[c("IVW","RIVW","mixIE","MRCS")]
  open_pdf(out, 8.4, 4.2, 11)
  par(mar=c(3.4,3.8,0.6,0.8), mgp=c(2.3,0.7,0), tcl=-0.3, las=1)
  ymax <- max(0.40, max(M, na.rm=TRUE)*1.10)
  bp <- barplot(M, beside=TRUE, names.arg=ord, col=cols, border=NA,
                space=c(0.1,0.85), ylim=c(0,ymax),
                ylab="Root mean squared error", xlab="", axes=FALSE)
  axis(2, at=pretty(c(0,ymax)))
  abline(h=pretty(c(0,ymax)), col="grey90", lwd=0.6)
  barplot(M, beside=TRUE, col=cols, border=NA, space=c(0.1,0.85),
          ylim=c(0,ymax), axes=FALSE, add=TRUE)
  mtext("Scenario", side=1, line=2.1)
  text(bp[4,], vals$MRCS + ymax*0.03, sprintf("%.3f", vals$MRCS),
       cex=0.58, col="grey25")
  legend("topleft", legend=c("IVW","RIVW","mixIE","MRCS"), fill=cols,
         border=NA, bty="n", cex=0.9, inset=c(0.01,0.02))
  invisible(dev.off()); cat("wrote", out, "\n")
}

## =====================================================================
## 2. Power curves (top) + null type-I-error bars (bottom)
## =====================================================================
make_power <- function(out = file.path(FIGDIR, "power.pdf")) {
  b <- c(-0.10,-0.05,-0.02,0,0.02,0.05,0.10)
  ## baked-in fallback (manuscript filtered run; IVW/RIVW/mixIE/MRCS)
  dat <- list(
    S0 = list(IVW =c(100,89,26,4,17,84,100), RIVW=c(100,88,25,4,18,83,100),
              mixIE=c(100,88.6,24.7,6,18,82.7,100), MRCS=c(100,94,30,4,24,91,100)),
    P2 = list(IVW =rep(100,7), RIVW=rep(100,7),
              mixIE=c(72.3,45.7,25,16.7,24.7,52.3,89.3), MRCS=c(98,54,13,5,16,55,99)),
    P7 = list(IVW =rep(100,7), RIVW=rep(100,7),
              mixIE=c(97,68,15.7,6.7,10.7,56,99.7), MRCS=c(99,63,16,5,12,55,99)))
  csv <- find_csv("power_all_methods.csv")
  if (!is.na(csv)) {
    pw <- read.csv(csv)
    dat <- lapply(split(pw, pw$Scenario), function(d){
      ms <- setdiff(unique(d$Method), "CARE")   # never plot CARE
      setNames(lapply(ms, function(m){
        dm <- d[d$Method==m,]; dm$Reject[match(b, dm$beta0)] }), ms)
    })
    dat <- dat[intersect(c("S0","P2","P7"), names(dat))]
    cat("power.pdf: using", csv, "\n")
  } else cat("power.pdf: using baked-in fallback\n")

  titles <- c(S0="S0: no pleiotropy", P2="P2: 30% invalid",
              P7="P7: 40% invalid (strong)")
  order_m <- c("IVW","RIVW","mixIE","MRCS")

  open_pdf(out, 11.5, 7.4, 12)
  layout(matrix(c(1,2,3, 4,4,4), nrow=2, byrow=TRUE), heights=c(1.35,1))
  par(mar=c(4.0,4.2,2.4,0.8), mgp=c(2.4,0.7,0), tcl=-0.3, las=1)
  for (nm in names(dat)) {
    P <- dat[[nm]]; ms <- intersect(order_m, names(P))
    plot(NA, xlim=range(b), ylim=c(0,100),
         xlab=expression(beta[0]),
         ylab=if (nm==names(dat)[1]) "Rejection rate (%)" else "",
         main=titles[nm] %||% nm, font.main=1, cex.main=1.25,
         cex.lab=1.15, cex.axis=1.05)
    abline(h=5, col="grey65", lwd=1); abline(v=0, col="grey88", lwd=0.8)
    for (m in ms)
      { lines(b, P[[m]], col=PAL[m], lty=LTY[m], lwd=LWD[m])
        points(b, P[[m]], col=PAL[m], pch=PCH[m], cex=2.2, bg="white", lwd=2.0) }
  }
  ## (No in-panel legend: the curves fill each panel. A single shared legend is
  ##  drawn in the bottom bar panel's empty top-right, identifying all methods.)
  ## bottom: type-I error at the null
  i0 <- which(b==0)
  allm <- intersect(order_m, Reduce(union, lapply(dat, names)))
  null_mat <- sapply(names(dat), function(nm) sapply(allm, function(m){
    v <- dat[[nm]][[m]]; if (is.null(v)) NA else v[i0] }))
  par(mar=c(3.6,4.2,2.4,0.8))
  bp <- barplot(null_mat, beside=TRUE, names.arg=titles[names(dat)] %||% names(dat),
                col=PAL[allm], border=NA, ylim=c(0,105),
                ylab="Type I error at null (%)",
                main="Rejection at the true null (beta0 = 0): nominal 5%",
                font.main=1, cex.main=1.2, cex.lab=1.15, cex.axis=1.05)
  abline(h=5, col="grey35", lwd=1.2, lty=2)
  text(c(bp), c(null_mat)+3, sprintf("%.0f", c(null_mat)), cex=0.72, col="grey20")
  ## one combined legend (line type + symbol + fill colour); placed top-left,
  ## above the small S0 bars where there is clear space.
  legend("topleft", legend=allm, col=PAL[allm], lty=LTY[allm],
         pch=PCH[allm], lwd=LWD[allm], bty="n", cex=0.95, pt.bg="white",
         pt.cex=1.3, ncol=2, inset=c(0.01,0.0))
  invisible(dev.off()); cat("wrote", out, "\n")
}

## =====================================================================
## 3. Winner's-curse: relative bias vs instrument strength
## =====================================================================
make_winners <- function(out = file.path(FIGDIR, "winners_curse.pdf")) {
  ## baked-in fallback (500-rep run)
  fb <- data.frame(
    h2 = rep(c(6e-5,1e-4,1.5e-4,2.5e-4,5e-4), each=5),
    Method = rep(c("IVW","mixIE","3-sample","RIVW","MRCS"), 5),
    RelBias = c(-51.9,-51.9,4.8,-44.6,-5.4,  -38.3,-38.7,0.5,-28.1,-0.3,
                -26.4,-26.7,0.1,-16.0,-3.0,  -12.6,-17.0,-0.2,-4.8,-0.2,
                -2.5,-84.9,-0.2,-0.0,-8.4))
  csv <- find_csv("winners_curse.csv")
  if (!is.na(csv)) { w <- read.csv(csv); cat("winners_curse.pdf: using", csv, "\n") }
  else { w <- fb; cat("winners_curse.pdf: using baked-in fallback\n") }

  h2s <- sort(unique(w$h2))
  ms  <- intersect(c("IVW","mixIE","3-sample","RIVW","MRCS"), unique(w$Method))
  getv <- function(m) sapply(h2s, function(h)
    { v <- w$RelBias[w$h2==h & w$Method==m]; if (length(v)) v[1] else NA })

  open_pdf(out, 7.6, 4.6, 11)
  par(mar=c(4.0,4.2,1.0,0.8), mgp=c(2.4,0.7,0), tcl=-0.3, las=1)
  xv <- seq_along(h2s)
  ylim <- range(c(-90, 10, unlist(lapply(ms, getv))), na.rm=TRUE)
  plot(NA, xlim=range(xv), ylim=ylim, xaxt="n",
       xlab=expression("instrument strength"~h^2~"(weak"%->%"strong)"),
       ylab="Relative bias (%)", cex.lab=1.05)
  axis(1, at=xv, labels=sprintf("%.1e", h2s), cex.axis=0.9)
  abline(h=0, col="grey60", lwd=1.1)
  for (m in ms)
    { lines(xv, getv(m), col=PAL[m], lty=LTY[m], lwd=LWD[m])
      points(xv, getv(m), col=PAL[m], pch=PCH[m], cex=1.8, bg="white", lwd=1.8) }
  legend("bottomleft", legend=ms, col=PAL[ms], lty=LTY[ms], pch=PCH[ms],
         lwd=LWD[ms], bty="n", cex=0.95, pt.bg="white", pt.cex=1.4,
         inset=c(0.02,0.04))
  ## annotate winner's-curse inflation if available
  if ("WCinflation" %in% names(w)) {
    wc <- sapply(h2s, function(h) w$WCinflation[w$h2==h][1])
    mtext(sprintf("WC inflation: %.2f", wc), side=3, at=xv, line=-1, cex=0.65,
          col="grey45")
  }
  invisible(dev.off()); cat("wrote", out, "\n")
}

## =====================================================================
## 4. Heterogeneity / identifiability figure (two panels)
##    Reads heterogeneity_sim.csv (cols: s, bias_IVW, bias_RIVW, bias_MRCS,
##    bias_mixIE, relbias_MRCS, relbias_mixIE, activation_rate, mean_pi).
##    Left: relative bias of IVW, RIVW, mixIE, MRCS vs heterogeneity s.
##    Right: MRCS guard spurious-activation rate vs s.
## =====================================================================
make_heterogeneity <- function(out = file.path(FIGDIR, "heterogeneity.pdf"),
                               beta0 = 0.4) {
  csv <- find_csv("heterogeneity_sim.csv")
  if (is.na(csv)) { cat("heterogeneity_sim.csv not found; skipping heterogeneity.pdf\n"); return(invisible()) }
  res <- read.csv(csv); cat("heterogeneity.pdf: using", csv, "\n")
  open_pdf(out, 9.5, 4.4)
  on.exit(dev.off())
  par(mfrow = c(1,2), mar = c(4.2,4.3,2.2,0.8), mgp = c(2.4,0.7,0),
      tcl = -0.3, las = 1)
  ## left panel: relative bias (%)
  rb_ivw  <- res$bias_IVW  / beta0 * 100
  rb_rivw <- res$bias_RIVW / beta0 * 100
  rb_mix  <- if ("relbias_mixIE" %in% names(res)) res$relbias_mixIE else res$bias_mixIE/beta0*100
  rb_mrcs <- if ("relbias_MRCS"  %in% names(res)) res$relbias_MRCS  else res$bias_MRCS /beta0*100
  yl <- range(0, rb_ivw, rb_rivw, rb_mix, rb_mrcs, na.rm = TRUE) * 1.1
  plot(res$s, rb_mrcs, type = "n", ylim = yl,
       xlab = "causal-effect heterogeneity (SD of log slope)",
       ylab = "relative bias (%)", main = "Bias under heterogeneity, zero pleiotropy",
       font.main = 1, cex.main = 1.1)
  abline(h = 0, col = "grey60", lwd = 1.1)
  lines(res$s, rb_ivw,  col = PAL["IVW"],  lwd = LWD["IVW"],  lty = LTY["IVW"]);  points(res$s, rb_ivw,  col = PAL["IVW"],  pch = PCH["IVW"],  cex = 1.5)
  lines(res$s, rb_rivw, col = PAL["RIVW"], lwd = LWD["RIVW"], lty = LTY["RIVW"]); points(res$s, rb_rivw, col = PAL["RIVW"], pch = PCH["RIVW"], cex = 1.5)
  lines(res$s, rb_mix,  col = PAL["mixIE"],lwd = LWD["mixIE"],lty = LTY["mixIE"]);points(res$s, rb_mix,  col = PAL["mixIE"],pch = PCH["mixIE"],cex = 1.5)
  lines(res$s, rb_mrcs, col = PAL["MRCS"], lwd = LWD["MRCS"], lty = LTY["MRCS"]); points(res$s, rb_mrcs, col = PAL["MRCS"], pch = PCH["MRCS"], cex = 1.8)
  legend("topleft", legend = c("IVW","RIVW","mixIE","MRCS"),
         col = PAL[c("IVW","RIVW","mixIE","MRCS")],
         lty = LTY[c("IVW","RIVW","mixIE","MRCS")],
         pch = PCH[c("IVW","RIVW","mixIE","MRCS")],
         lwd = LWD[c("IVW","RIVW","mixIE","MRCS")], bty = "n", cex = 0.9)
  ## right panel: spurious activation rate (%)
  act <- res$activation_rate * 100
  plot(res$s, act, type = "o", col = PAL["MRCS"], pch = 19, lwd = LWD["MRCS"],
       cex = 1.8, ylim = c(0,100),
       xlab = "causal-effect heterogeneity (SD of log slope)",
       ylab = "MRCS guard activation rate (%)",
       main = "Spurious activation (no pleiotropy present)",
       font.main = 1, cex.main = 1.1)
  abline(h = 5, col = "grey60", lty = 2)
  if ("mean_pi" %in% names(res))
    text(res$s, act + 4, sprintf("pi=%.2f", res$mean_pi), cex = 0.7, col = "grey30")
  cat("wrote", out, "\n")
}

## ---- run all ---------------------------------------------------------
make_rmse()
make_power()
make_winners()
make_heterogeneity()
cat("\nAll figures written to", normalizePath(FIGDIR), "\n")
