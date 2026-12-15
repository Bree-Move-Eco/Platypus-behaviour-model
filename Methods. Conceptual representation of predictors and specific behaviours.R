# Figure 2: accelerometry and rolling predictor examples across five behaviours
# Individual B. Predictor curves are updated at 50 Hz using a 1-second rolling window.
# NOTE: Rolling curves are for conceptual visualisation; they are not the event-level
# predictor values used to train the original Random Forest models.

input_file <- 'combined_behaviour_ALLindividuals_accelerometer_output.csv'
output_file <- 'individual_B_five_behaviours_rolling_predictors.png'
fs <- 50L
rolling_seconds <- 1
rolling_n <- as.integer(fs * rolling_seconds)

ids <- c(Diving='D1B', Grooming='G1B', Foraging='F1B',
         'Burrow rest'='RB1B', 'Surface rest'='RS1B')
axis_colors <- c('#126782','#d67a36','#7b58a6')
summary_color <- '#126782'
engineered_color <- '#a06383'

d <- read.csv(input_file, check.names=FALSE)
needed <- c('Individual','WindowID','x_axis','y_axis','z_axis',
            'x_Dynamic','y_Dynamic','z_Dynamic','ODBA')
stopifnot(all(needed %in% names(d)))

samples <- lapply(ids, function(wid) {
  s <- d[d$Individual=='B' & d$WindowID==wid, , drop=FALSE]
  if (wid=='RB1B') {
    s <- head(s, 200)  # Burrow rest: 4 s at 50 Hz
  } else if (wid!='D1B') {
    s <- head(s, 250)  # Other non-diving behaviours: 5 s
  }
  if (nrow(s)<2L) stop('Insufficient samples for ',wid)
  s
})

fft_stats <- function(x, fs=50) {
  x <- x - mean(x,na.rm=TRUE)
  x[!is.finite(x)] <- 0
  n <- length(x)
  k <- seq_len(floor(n/2))
  power <- Mod(fft(x)[k+1L])^2
  freq <- k*fs/n
  if (sum(power)<=.Machine$double.eps) {
    return(list(freq=freq,p=rep(0,length(freq)),domF=NA_real_,
                centroid=NA_real_,entropy=NA_real_))
  }
  p <- power/sum(power)
  list(freq=freq,p=p,domF=freq[which.max(power)],
       centroid=sum(freq*p),
       entropy=-sum(p*log(p+1e-12))/log(length(p)))
}

# Rolling window is trailing: at time t, uses samples max(1,t-49):t.
# First 49 points are NA so each displayed statistic uses exactly 50 samples.
rolling_predictors <- function(s, n=50L) {
  N <- nrow(s)
  out <- data.frame(Time_s=(seq_len(N)-1)/fs,
                    Mean_ODBA=rep(NA_real_,N), CV_Y=rep(NA_real_,N))
  if (N<n) return(out)
  for (i in n:N) {
    z <- s[(i-n+1L):i, ,drop=FALSE]
    means <- c(mean(z$x_Dynamic,na.rm=TRUE),
               mean(z$y_Dynamic,na.rm=TRUE),
               mean(z$z_Dynamic,na.rm=TRUE))
    mean_odba <- mean(z$ODBA,na.rm=TRUE)
    sd_y <- sd(z$y_Dynamic,na.rm=TRUE)
    out$Mean_ODBA[i] <- mean_odba
    out$CV_Y[i] <- sd_y/(abs(means[2])+1e-6)
  }
  out
}

rolling <- lapply(samples,rolling_predictors,n=rolling_n)
ffts <- lapply(samples,function(s) fft_stats(s$y_axis,fs))
fft_max <- max(unlist(lapply(ffts,function(f) f$p)),na.rm=TRUE)

# Export time-series values so the figure can be independently checked.
rolling_export <- do.call(rbind, Map(function(z,nm) {
  z$Behaviour <- nm
  z$WindowID <- unname(ids[nm])
  z[,c('Behaviour','WindowID','Time_s','Mean_ODBA','CV_Y')]
},rolling,names(rolling)))
write.csv(rolling_export,'individual_B_rolling_predictors_50Hz.csv',row.names=FALSE)

# Plot one predictor per panel, retaining its actual (unscaled) values.
plot_single <- function(z, predictor, line_color) {
  x <- z$Time_s
  y <- z[[predictor]]
  ok <- is.finite(y)
  if (!any(ok)) {
    plot.new()
    title(main='Insufficient data for 1-s rolling window',cex.main=.8)
    return(invisible(NULL))
  }
  yr <- range(y[ok])
  if (diff(yr)==0) yr <- yr+c(-.1,.1)
  plot(x,y,type='l',col=line_color,lwd=1.6,xlab='Time (s)',
       ylab=predictor,ylim=yr,las=1,cex.axis=.8)
  invisible(NULL)
}

plot_figure <- function() {
  oldpar <- par(no.readonly=TRUE)
  on.exit(par(oldpar))
  par(mfrow=c(4,5),mar=c(4.4,3.8,2.8,3.0),
      oma=c(2.0,7.5,3.0,1.0),cex.axis=.85)
  for (r in 1:4) for (j in seq_along(samples)) {
    s <- samples[[j]]
    nm <- names(samples)[j]
    if (r==1) {
      t <- (seq_len(nrow(s))-1)/fs
      a <- as.matrix(s[,c('x_axis','y_axis','z_axis')])
      a <- sweep(a,2,colMeans(a,na.rm=TRUE),'-')
      a <- sweep(a,2,c(3.4,1.7,0),'+')
      matplot(t,a,type='l',lty=1,col=axis_colors,lwd=1.1,
              xlab='Time (s)',ylab='',yaxt='n',
              main=sprintf('%s | %s | %.2f s',nm,ids[j],nrow(s)/fs))
      axis(2,at=c(0,1.7,3.4),labels=c('Z','Y','X'),las=1)
    } else if (r==2) {
      plot_single(rolling[[j]],'Mean_ODBA',summary_color)
    } else if (r==3) {
      plot_single(rolling[[j]],'CV_Y',engineered_color)
    } else {
      f <- ffts[[j]]
      plot(f$freq,f$p,type='l',xlim=c(0,12),ylim=c(0,fft_max*1.08),
           col=axis_colors[1],lwd=1.2,xlab='Frequency (Hz)',ylab='')
      if (is.finite(f$domF)) abline(v=f$domF,col='#cf5a38',lty=2,lwd=1.4)
      if (is.finite(f$centroid)) abline(v=f$centroid,col='#6e50a4',lty=3,lwd=1.4)
      legend('topright',legend=c(sprintf('domF %.2f Hz',f$domF),
                                 sprintf('centroid %.2f Hz',f$centroid),
                                 sprintf('entropy %.2f',f$entropy)),bty='n',cex=.66)
    }
  }
  row_labels <- c('A  Tri-axial acceleration (centred, offset)',
                  'B  Mean_ODBA (1-s rolling)',
                  'C  CV_Y (1-s rolling)',
                  'D  FFT relative power (sway)')
  row_positions <- c(.875,.625,.375,.125)
  for (k in seq_along(row_labels)) {
    mtext(row_labels[k],side=2,outer=TRUE,line=3.5,
          at=row_positions[k],las=0,cex=1.0)
  }
}

png(output_file,width=7000,height=4000,res=260)
plot_figure()
dev.off()
cat('\nSaved:',normalizePath(output_file),'\n')

if (requireNamespace('png',quietly=TRUE)) {
  grid::grid.newpage()
  grid::grid.raster(png::readPNG(output_file))
} else {
  message('To view in RStudio Plots: install.packages("png")')
}

