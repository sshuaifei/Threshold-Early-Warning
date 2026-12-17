draw_simulation_figure <- function(d, stem) {
  stopifnot(nrow(d) == 32L, all(is.finite(d$rmse_gain_percent)))
  targets <- c("t1", "t2", "H1", "H2")
  cols <- c(t1="#24618A", t2="#6F9FBD", H1="#B65B39", H2="#D3A155")
  shapes <- c(t1=21L, t2=24L, H1=22L, H2=23L)
  offset <- c(t1=.225, t2=.075, H1=-.075, H2=-.225)
  groups <- sort(unique(d$display_group))
  group_labels <- lapply(groups, function(g) {
    v <- d[d$display_group==g, ][1L, ]
    if(abs(v$rho-.5)>1e-9) return(bquote(rho==.(sprintf("%.2f", v$rho))))
    if(abs(v$omega1)>1e-9) return(bquote(omega[1]==.(sprintf("%+.2f", v$omega1))))
    bquote(dot(pi)==.(sprintf("%.2f", v$pi_true)))
  })
  sim_save(stem, function() {
    par(mar=c(3.5,5.3,2.5,.65), xpd=FALSE, mgp=c(2.2,.55,0),
        col.axis="#303030", col.lab="#303030", fg="#303030")
    plot(NA, xlim=c(-20,90), ylim=c(.45,8.55), axes=FALSE,
         xlab="RMSE reduction (%)", ylab="")
    axis(1, at=seq(-20,80,20), labels=seq(-20,80,20), cex.axis=.96)
    axis(2, at=8:1, labels=as.expression(group_labels), las=1, tick=FALSE,
         cex.axis=.96)
    box(bty="l", col="#505050", lwd=.7)
    abline(v=0, col="#979797", lty=2, lwd=.8)
    for(k in targets) {
      z <- d[d$parameter==k, ]
      y <- 9-match(z$display_group, groups)+offset[k]
      points(z$rmse_gain_percent, y, pch=shapes[k], bg=cols[k],
             col="#454545", cex=1.18, lwd=.55)
    }
    legend("top", inset=c(0,-.08), legend=as.expression(list(
      quote(t[1]),quote(t[2]),quote(H[1]),quote(H[2]))),
      pch=shapes, pt.bg=cols, col="#454545", ncol=4, bty="n",
      cex=1.05, pt.cex=1.05, xpd=NA, x.intersp=.7)
  }, height=4.15)
}

draw_application_figure <- function(q, stem) {
  stopifnot(length(unique(q$pi))==54L, all(table(q$parameter)==54L))
  pcols <- c(t1="#24618A",t2="#6F9FBD",H1="#C28A26",H2="#B95639",H3="#3F7865")
  sim_save(stem, function() {
    par(mar=c(3.6,4.3,2.4,1.2), xpd=FALSE, mgp=c(2.3,.55,0),
        col.axis="#303030", col.lab="#303030", fg="#303030")
    plot(NA, xlim=c(0,.53), ylim=c(-1.5,1.6), axes=FALSE,
         xlab=expression("Misclassification magnitude used in estimation, "*dot(pi)),
         ylab="Threshold (baseline score SD)")
    axis(1, at=c(0,.1,.2,.3,.4,.53), labels=c("0.00","0.10","0.20","0.30","0.40","0.53"))
    axis(2, at=seq(-1.5,1.5,.5), las=1)
    box(bty="l", col="#505050", lwd=.7)
    for(k in c("t1","t2","H1","H2","H3")){
      z <- q[q$parameter==k, ]; z <- z[order(z$pi), ]
      ok <- is.finite(z$value)
      if(substr(k,1,1)=="t")
        lines(z$pi, z$value, col=pcols[k], lty=if(k=="t1")1 else 2, lwd=1.6)
      else
        points(z$pi[ok], z$value[ok], col=pcols[k],
               pch=c(H1=16L,H2=17L,H3=15L)[k], cex=.50)
    }
    legend("top", inset=c(0,-.08), ncol=5, bty="n", cex=1.05,
           legend=as.expression(list(quote(t[1]),quote(t[2]),quote(H[1]),quote(H[2]),quote(H[3]))),
           col=pcols, lty=c(1,2,NA,NA,NA), pch=c(NA,NA,16,17,15),
           lwd=c(1.6,1.6,NA,NA,NA), pt.cex=.75, seg.len=1.6, x.intersp=.6, xpd=NA)
  }, height=3.85)
}
