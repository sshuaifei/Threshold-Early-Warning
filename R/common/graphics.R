sim_ink <- '#253541'
sim_muted <- '#687780'
sim_export_fonts <- function(file,format=c('eps','pdf')) {
 format<-match.arg(format)
 gs<-getOption('SIM_GHOSTSCRIPT',Sys.getenv('R_GSCMD',unset=''))
 if(!nzchar(gs)){
  found<-Sys.which(c('gs','gswin64c','gswin32c'))
  found<-unname(found[nzchar(found)]);if(length(found))gs<-found[1L]
 }
 if(!nzchar(gs))stop('Publication font export requires Ghostscript. Install it or set options(SIM_GHOSTSCRIPT="path/to/gswin64c.exe").')
 tmp<-tempfile('font_export_',tmpdir=dirname(file),fileext=paste0('.',format))
 on.exit(unlink(tmp),add=TRUE)
 options<-if(format=='eps')c('-sDEVICE=eps2write','-dNoOutputFonts')else
  c('-sDEVICE=pdfwrite','-dEmbedAllFonts=true','-dSubsetFonts=true','-dPDFSETTINGS=/prepress')
 args<-c('-q','-dSAFER','-dBATCH','-dNOPAUSE',options,
  shQuote(paste0('-sOutputFile=',tmp)),shQuote(normalizePath(file,winslash='/',mustWork=TRUE)))
 log<-system2(gs,args,stdout=TRUE,stderr=TRUE)
 status<-attr(log,'status');if(is.null(status))status<-0L
 if(status!=0L||!file.exists(tmp)||file.info(tmp)$size==0)
  stop('Ghostscript font export failed: ',paste(log,collapse='\n'))
 if(!file.copy(tmp,file,overwrite=TRUE))stop('Could not save font-safe figure: ',file)
 invisible(file)
}
sim_save <- function(stem,draw,height,width=180/25.4) {
 dir.create(dirname(stem),recursive=TRUE,showWarnings=FALSE)
 for(fmt in c('eps','pdf','png')){
  f<-paste0(stem,'.',fmt)
  if(fmt=='eps')postscript(f,onefile=FALSE,horizontal=FALSE,paper='special',width=width,height=height,family='Helvetica',pointsize=9,bg='white')
  if(fmt=='pdf')pdf(f,width=width,height=height,family='Helvetica',pointsize=9,useDingbats=FALSE,bg='white')
  if(fmt=='png')png(f,width=width,height=height,units='in',res=600,pointsize=9,bg='white',type=if(capabilities('cairo'))'cairo' else getOption('bitmapType'))
  tryCatch({
   par(family=if(fmt=='png')'sans' else 'Helvetica',fg=sim_ink,col.axis=sim_muted,col.lab=sim_ink,
    lend='round',ljoin='round',lwd=.7,tcl=-.22,mgp=c(2.2,.5,0),xaxs='i',yaxs='i',bty='l')
   draw()
  },finally=dev.off())
  if(fmt%in%c('eps','pdf'))sim_export_fonts(f,fmt)
 }
 invisible(paste0(stem,c('.eps','.pdf','.png')))
}
