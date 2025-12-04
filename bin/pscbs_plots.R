#!/usr/bin/env Rscript
# This scipt generates the pscbs plots as png files.

library(getopt)
library(grid) # for textGrob (plot title)
library(GenomicRanges)

spec <- matrix(c(   'SNPfile',                  'f', 1, "character",
                    'segments',                 's', 1, "character",
                    'outfile',                  'o', 1, "character",
                    'chrLengthFile',            'l', 1, "character",
                    'geneAnnotationFile',       'b', 1, "character",
                    'pp',                       'p', 1, "character",
                    'outDir',                   'x', 1, "character",
                    'sex',                      'g', 1, "character",
                    'crest_YN',                 'y', 1, "character",
                    'ID',                       'i', 1, "character",
                    'helperFunctionsScript',	  'h', 1, "character",
                    'annotateCNAscript',	      'j', 1, "character",
                    'ACEseq_Rdata',	            'a', 2, "character",
                    'ymaxcov_threshold',        't', 1, "numeric",
                    'annotatePlotsWithGenes',   'c', 1, "character"
), ncol = 4, byrow = TRUE)
opt = getopt(spec);
for(item in names(opt)){
    assign( item, opt[[item]])
}

if (annotatePlotsWithGenes == "true") {
  annotatePlotsWithGenes = T
} else {
  annotatePlotsWithGenes = F
}

crestFile = NULL


cat(paste0("SNPfile: ",SNPfile,"\n\n"))
cat(paste0("segments: ",segments,"\n\n"))
cat(paste0("outfile: ",outfile,"\n\n"))
cat(paste0("chrLengthFile: ",chrLengthFile,"\n\n"))
cat(paste0("geneAnnotationFile: ",geneAnnotationFile,"\n\n"))
cat(paste0("pp: ",pp,"\n\n"))
cat(paste0("outDir: ",outDir,"\n\n"))
cat(paste0("sex: ",sex,"\n\n"))
cat(paste0("crest_YN: ",crest_YN,"\n\n"))
cat(paste0("ID: ",ID,"\n\n"))
cat(paste0("ymaxcov_threshold: ",ymaxcov_threshold,"\n\n"))
cat(paste0("annotatePlotsWithGenes: ",annotatePlotsWithGenes,"\n\n"))
if (exists("ACEseq_Rdata")) {cat(paste0("ACEseq_Rdata: ",ACEseq_Rdata,"\n\n"))}
cat("\n")

#source( file.path(pipelineDir, "pscbs_plots_functions.R") )
source(  helperFunctionsScript )
source(  annotateCNAscript ) # provides function <annotateCNA> from ACEseq


geneAnnotations = read.table(geneAnnotationFile, sep = "\t", header = T, stringsAsFactors = F)

getD   = function(alpha, P) 		    alpha * P + 2 * (1-alpha) # if we have a contamination of (1-alpha) with a diploid sample, we observe getD ploidy
getTCN = function(tcnMean, D, alpha) 	    (tcnMean * D - 2*(1-alpha)) / alpha
getAF  = function(meanCovT, TCN, alpha)	    (meanCovT / 10000) / (alpha * as.numeric(TCN) + 2*(1-alpha))
getBAF = function(meanCovB, TCN, AF, alpha) (meanCovB / AF - (1-alpha)) / (alpha * as.numeric(TCN))
getDH  = function(BAF) 			    2 * (abs(BAF - 0.5))
getC1  = function(DH, TCN) 		    0.5 * ( 1 - as.numeric(DH) ) * as.numeric(TCN)

cnvkit_completeSeg = function( comb, Ploidy, Purity, id, solution_possible=NA ) {
  
  if (! is.null(comb$tcnMeanRaw) ) {
    comb$tcnMean <- comb$tcnMeanRaw
  }
  comb$tcnMeanRaw <- comb$tcnMean
  Purity = as.numeric(Purity)
  Ploidy = as.numeric(Ploidy)
  
  #calculate correct TCN with estimated ploidy and purity
  D = getD(alpha = Purity, P = Ploidy)
  comb$tcnMean = getTCN(tcnMean = comb$tcnMean, D = D, alpha = Purity)
  
  comb_withoutXY = comb[comb$chromosome %in% seq(22),]
  fullPloidyLength <- sapply(unique(round(comb_withoutXY$tcnMean)), function(i) sum( as.numeric( comb_withoutXY[round(comb_withoutXY$tcnMean)==i, "length"] ) ) )
  fullPloidyTab <- data.frame( ploidy=unique(round(comb_withoutXY$tcnMean)), length=fullPloidyLength )
  fullPloidyTab = fullPloidyTab[order(fullPloidyTab$length, decreasing=T),]
  fullPloidy <- fullPloidyTab[1,"ploidy"]
  fullPloidies = fullPloidy
  if ( nrow(fullPloidyTab)>1 && fullPloidyTab[2,"length"] / fullPloidyTab[1,"length"] > 0.90 ){
    cat("WARNING more than one plausible full ploidy found, the selected solution might not be the correct one\n")
    cat("Cannot clearly go for one full ploidy. Cumulative lengths of segments representing 2 most prominent ploidies are quite similar:\n")
    cat(paste0("(",round(fullPloidyTab[1,"length"],1),"bp vs ",round(fullPloidyTab[2,"length"],1),"bp)\n"))
    fullPloidies = c(fullPloidies, fullPloidyTab[2,"ploidy"])
  }
  rm(comb_withoutXY)
  

  comb$AF = NA
  comb$BAF = NA
  comb$dhMean = NA
  comb$c1Mean = NA
  comb$c2Mean = NA
  comb$A = NA
  comb$B = NA
  comb$genotype = NA
  comb$TCN = NA
  comb$GNL = NA
  
  # for balanced alleles split cn equally
  sel = which(comb$peaks == 1 & 
                comb$meanCovT != "NA" & 
                comb$tcnMean != "NA" & 
                comb$meanCovB != "NA" & 
                comb$meanCovB != "NaN")
  
  comb$dhMean[sel] = 0
  comb$c1Mean[sel] = comb$tcnMean[sel] / 2
  comb$c2Mean[sel] = comb$tcnMean[sel] / 2
  rm(sel)
  
  # unbalanced correct with allelic factor
  sel = which(comb$peaks == 2 & 
                comb$meanCovT != "NA" & 
                comb$tcnMean != "NA" & 
                comb$meanCovB != "NA" & 
                comb$meanCovB != "NaN")
  
  comb$AF[sel] = getAF(meanCovT = comb$meanCovT[sel], TCN = comb$tcnMean[sel], alpha = Purity)
  comb$BAF[sel] = getBAF(meanCovB = comb$meanCovB[sel], TCN = comb$tcnMean[sel], AF = comb$AF[sel], alpha = Purity)
  comb$dhMean[sel] = getDH(BAF = comb$BAF[sel])
  sel_dh = which(comb$dhMean > 1)
  comb$dhMean[sel_dh] = 1
  comb$c1Mean[sel] = getC1(DH = comb$dhMean[sel], TCN = comb$tcnMean[sel])
  sel_c1 = which(comb$c1Mean < 0)
  comb$c1Mean[sel_c1] = 0
  comb$c2Mean[sel] = as.numeric(comb$tcnMean[sel]) - as.numeric(comb$c1Mean[sel])

  rm(sel)
  
  sel = which(is.na(comb$dhMean))
  comb$c1Mean[sel] = NA
  comb$c2Mean[sel] = NA
  rm(sel)
  
  # check whether difference to closest plausible copy number is >0.3
  # if so => assume subpopulation
  sel = which(!is.na(comb$dhMean))
  for ( s in seq_along(sel)){
    if ( abs( round( as.numeric( comb$c2Mean[sel[s]] ),0 ) - as.numeric( comb$c2Mean[sel[s]] ) ) <= 0.3 |
         abs( round( as.numeric( comb$c2Mean[sel[s]] ),0 ) - as.numeric( comb$c2Mean[sel[s]] ) ) >= 0.7 ){
      comb$A[sel[s]] = round(as.numeric(comb$c2Mean[sel[s]]), 0)
    }else{
      comb$A[sel[s]] = "sub"
    }
    if ( abs( round( as.numeric( comb$c1Mean[sel[s]] ),0 ) - as.numeric( comb$c1Mean[sel[s]] ) ) <= 0.3 |
         abs( round( as.numeric( comb$c1Mean[sel[s]] ),0 ) - as.numeric( comb$c1Mean[sel[s]] ) ) >= 0.7 ){
      comb$B[sel[s]] = round(as.numeric(comb$c1Mean[sel[s]]), 0)
    }else{
      comb$B[sel[s]] = "sub"
    }
    comb$genotype[sel[s]] = paste(comb$A[sel[s]], comb$B[sel[s]], sep=":")
  }
  rm(sel)           
  
  sel = which( ! is.na(comb$tcnMean) &
                 ! is.na(comb$A) &
                 ! is.na(comb$B) )
  
  for (s in seq_along(sel)){
    if ( comb$A[sel[s]] != "sub" & comb$B[sel[s]] != 'sub'){
      comb$TCN[sel[s]] <- as.numeric(comb$A[sel[s]]) + as.numeric(comb$B[sel[s]]) 
    }else {
      comb$TCN[sel[s]] <- "sub"
    }
  }
  rm(sel)
  
  # classify according to dh and copy numbers
  # all segments with defined peak were heterozygous in the normal tissue
  sel <- which( ! is.na(comb$tcnMean) & 
                  ! is.na(comb$dhMean)  &
                  comb$TCN != "sub" &
                  comb$TCN == 2 &
                  #		      comb$TCN == fullPloidy &
                  comb$dhMean == 0 )
  comb$GNL[sel] <- 'neutral'
  rm(sel)
  
  sel <- which( ! is.na(comb$tcnMean) & 
                  ! is.na(comb$dhMean)  &
                  comb$TCN != "sub" &
                  #	      	      comb$TCN == fullPloidy &
                  comb$TCN == 2 &
                  (round(comb$c1Mean) == 0 |
                     round(comb$c2Mean) == 0 ) )
  
  comb$GNL[sel] <- 'cnLOH'
  rm(sel)
  
  sel <- which( ! is.na(comb$tcnMean) & 
                  ! is.na(comb$dhMean)  &
                  comb$TCN != "sub" &
                  #	      	      comb$TCN == fullPloidy &
                  comb$TCN == 2 &
                  ( round(comb$c1Mean) != 0 &
                      round(comb$c2Mean) != 0   ) & 
                  comb$dhMean > 0 )
  
  comb$GNL[sel] <- 'mixDH'
  rm(sel)
  
  sel <- which( ! is.na(comb$tcnMean) & 
                  ! is.na(comb$dhMean)  &
                  comb$TCN != "sub" &
                  #	      	      comb$TCN > fullPloidy &
                  comb$TCN > 2 &
                  (round(comb$c1Mean) == 0 |
                     round(comb$c2Mean) == 0 ) )
  
  comb$GNL[sel] <- 'LOHgain'
  rm(sel)
  
  sel <- which( ! is.na(comb$tcnMean) & 
                  ! is.na(comb$dhMean)  &
                  comb$TCN != "sub" &
                  #	      	      comb$TCN > fullPloidy &
                  comb$TCN > 2 &
                  ( round(comb$c1Mean) != 0 &
                      round(comb$c2Mean) != 0 ) )
  
  comb$GNL[sel] <- 'gain'
  rm(sel)
  
  sel <- which( ! is.na(comb$tcnMean) & 
                  ! is.na(comb$dhMean)  &
                  comb$TCN != "sub" &
                  #	      	      comb$TCN < fullPloidy &
                  comb$TCN < 2 &
                  ( round(comb$c1Mean) != 0 &
                      round(comb$c2Mean) != 0 ) )
  
  comb$GNL[sel] <- 'loss'
  rm(sel)
  
  sel <- which( ! is.na(comb$tcnMean) & 
                  ! is.na(comb$dhMean)  &
                  comb$TCN != "sub" &
                  #	      	      comb$TCN < fullPloidy &
                  comb$TCN < 2 &
                  (round(comb$c1Mean) == 0 |
                     round(comb$c2Mean) == 0 ) )
  
  comb$GNL[sel] <- 'LOH'
  rm(sel)
  
  sel <- which( comb$TCN == 'sub' )
  comb$GNL[sel] <- 'sub'
  
  
  # sex specific
  if (sex == "male") {
    sel = which(comb$chromosome == 23 | comb$chromosome == 24)
    comb$tcnMean[sel] = comb$tcnMean[sel] / 2
    comb$A[sel] = round(comb$tcnMean[sel], 0)
    comb$B[sel] = NA
    comb$AF[sel] = NA
    comb$BAF[sel] = NA
    comb$dhMean[sel] = NA
    comb$c1Mean[sel] = NA
    comb$c2Mean[sel] = NA  
    comb$genotype[sel] = comb$A[sel]
    comb$TCN[sel] = comb$A[sel]
    rm(sel)
    
    #		sel = which((comb$chromosome == 23 | comb$chromosome == 24) & (comb$TCN == (fullPloidy/2)))
    sel = which((comb$chromosome == 23 | comb$chromosome == 24) & (comb$TCN == 1))
    comb$GNL[sel] = "neutral"
    rm(sel)
    
    sel = which((comb$chromosome == 23 | comb$chromosome == 24) & (comb$TCN > 1 ))
    comb$GNL[sel] = "gain"
    rm(sel)
    
    sel = which((comb$chromosome == 23 | comb$chromosome == 24) & (comb$TCN < 1))
    comb$GNL[sel] = "loss"
    rm(sel)
  }else if (sex == "klinefelter") {
    sel = which(comb$chromosome == 24)
    comb$tcnMean[sel] = comb$tcnMean[sel] / 2
    comb$A[sel] = round(comb$tcnMean[sel], 0)
    comb$B[sel] = NA
    comb$AF[sel] = NA
    comb$BAF[sel] = NA
    comb$dhMean[sel] = NA
    comb$c1Mean[sel] = NA
    comb$c2Mean[sel] = NA  
    comb$genotype[sel] = comb$A[sel]
    comb$TCN[sel] = comb$A[sel]
    rm(sel)
    
    sel = which((comb$chromosome == 24) & (comb$TCN == 1 ))
    comb$GNL[sel] = "neutral"
    rm(sel)
    
    sel = which((comb$chromosome == 24) & (comb$TCN > 1 ))
    comb$GNL[sel] = "gain"
    rm(sel)
    
    sel = which((comb$chromosome == 24) & (comb$TCN < 1 ))
    comb$GNL[sel] = "loss"
    rm(sel)
    
  } else if (sex == "female") {
    sel = which(comb$chromosome == 24)
    if (length(sel) >= 1) {
      comb = comb[-sel, ]
    }
    rm(sel)
  }
  
  sel = which(comb$map == "homozygousDel")
  if (length(sel)>0){
    comb$TCN[sel] = 0
    comb$tcnMean[sel] = 0
    comb$A[sel] = 0
    comb$B[sel] = 0
    comb$dhMean[sel] = 0
    comb$c1Mean[sel] = 0
    comb$c2Mean[sel] = 0
    comb$GNL[sel] = "homozygousDel"
    comb$map[sel] = 'mappable'
  }
  
  if (length(sel)>0){		  
    sel = which((comb$map == "unmappable") & (comb$chromosome != 23) & (comb$chromosome != 24))
    comb$TCN[sel] = NA
    comb$tcnMean[sel] = NA
    comb$A[sel] = NA
    comb$B[sel] = NA
    comb$dhMean[sel] = NA
    comb$c1Mean[sel] = NA
    comb$c2Mean[sel] = NA
    comb$GNL[sel] = NA
  }
  
  
  combBeforeAnnotation = comb
  resultList = lapply(seq_along(fullPloidies), function(i) {
    fullPloidy = fullPloidies[i]
    cat(paste0("Generating results for fullPloidy=",fullPloidy,"\n"))
    
    comb <- annotateCNA(seg.df = combBeforeAnnotation, ploidy=fullPloidy, cut.off = 0.7, TCN.colname = "tcnMean",
                        c1Mean.colname = "c1Mean", c2Mean.colname = "c2Mean", sex=sex)
    
    #format data so that no e-x is used and 0.5 is rounded to the next bigger value for start and next lower for end of a segment
    comb$start	<- as.integer(ceiling(comb$start))
    comb$end	<- as.integer(floor(comb$end))
    comb		<- comb[order(comb$chromosome, comb$start),]
    comb_out   	<- format(comb, scientific = FALSE, trim = TRUE)
    colnames(comb_out)[1] <- "chromosome"
    
    if ( i==1 ) {
      filename.combProExtra = paste0("",outDir, "/",id, "_comb_pro_extra",round(Ploidy, digits = 3), "_",Purity, ".txt")
      importantFile = paste0("",outDir, "/",id, "_most_important_info",round(Ploidy, digits = 3), "_",Purity, ".txt")
      tabFileForJson = paste0("",outDir, "/",id, "_cnv_parameter_",round(Ploidy, digits = 3), "_",Purity, ".txt")
    } else {
      filename.combProExtra = paste0("",outDir, "/",id, "_comb_pro_extra",round(Ploidy, digits = 3), "_",Purity, ".roundPloidy",fullPloidy,".txt")
      importantFile = paste0("",outDir, "/",id, "_most_important_info",round(Ploidy, digits = 3), "_",Purity, ".roundPloidy",fullPloidy,".txt")
      tabFileForJson = paste0("",outDir, "/",id, "_cnv_parameter_",round(Ploidy, digits = 3), "_",Purity, ".roundPloidy",fullPloidy,".txt")
    }
    
    write.table(comb_out, filename.combProExtra, sep = "\t", row.names = FALSE, quote = FALSE)
    
    if(any(grepl("crest", colnames(comb_out))))  {
      names(comb_out)[names(comb_out)=="crest"] <- 'SV.Type'
    }
    
    
    # colnames(important_sub) <- c('chromosome', 'start', 'end', 'length', 'covRatio', 'TCN', 'SV.Type', 'c1Mean', 'c2Mean', 'dhEst', 'dhSNPs',  'genotype', 'GNL', 'NbrOfHetSNPs','minStart', 'maxStart', 'minEnd', 'maxEnd' )
    # important_sub 	    <- format(important_sub, scientific = FALSE, trim = TRUE)
    # 
    # qual = sum( important_sub$GNL != 'sub', na.rm=TRUE) / sum(!is.na(important_sub$GNL))
    # importantFile = paste0(outDir,"/",id,"_most_important_info",round(Ploidy, digits = 3),"_",Purity,".txt")
    # 
    # #change parameter names for json conversion output
    # normalContamination= 1-purity
    # goodnessOfFit=qual
    # caller = "ACEseq"
    # gender = sex
    # tabFileForJson = paste0(outDir,"/",id,"_cnv_parameter_",round(Ploidy, digits = 3),"_",Purity,".txt")
    # write.table( data.frame( normalContamination, Ploidy, goodnessOfFit, gender, solution_possible ), tabFileForJson, row.names=FALSE, col.names=TRUE, quote=FALSE, sep='\t' )
    # 
    # write.table(paste0("#purity:",Purity,"\n#ploidy:",Ploidy,"\n#roundPloidy:",fullPloidy,"\n#fullPloidy:",fullPloidy,"\n#quality:",qual,"\n#assumed sex:",sex), importantFile, col.names=FALSE, row.names=FALSE, quote=FALSE )
    # write.table( important_sub,
    #              importantFile,
    #              sep = "\t", row.names = FALSE, quote = FALSE, append=TRUE ) 
    
    important_cols <- c('chromosome', 'start', 'end', 'length', 'tcnMeanRaw', 'tcnMean', 'SV.Type', 'c1Mean', 'c2Mean', 'dhMean', 'dhMax', 'genotype', 'GNL', 'tcnNbrOfHets','minStart', 'maxStart', 'minStop', 'maxStop')
    # important_cols <- c('#chromosome', 'start', 'end', 'length', 'tcnMeanRaw', 'tcnMean', 'SV.Type', 'c1Mean', 'c2Mean', 'dhMean', 'dhMax', 'genotype', 'CNA.type', 'tcnNbrOfHets','minStart', 'maxStart', 'minStop', 'maxStop')
    print(colnames(comb_out))
    important_sub  <- comb_out[,important_cols]
    
    colnames(important_sub) <- sub("tcnMeanRaw", "covRatio", colnames(important_sub))
    colnames(important_sub) <- sub("tcnMean", "TCN", colnames(important_sub))
    colnames(important_sub) <- sub("SV.Type", "SV.Type", colnames(important_sub))
    colnames(important_sub) <- sub("dhMean", "dhEst", colnames(important_sub))
    colnames(important_sub) <- sub("dhMax", "dhSNPs", colnames(important_sub))
    colnames(important_sub) <- sub("tcnNbrOfHets", "NbrOfHetsSNPs", colnames(important_sub))
    
    important_sub 	    <- format(important_sub, scientific = FALSE, trim = TRUE)
    qual = sum( as.numeric(comb$length[abs(comb$tcnMean - round(comb$tcnMean)) <= 0.3])  ) / sum(as.numeric(comb$length))
    
    
    #change parameter names for json conversion output
    tcc= Purity
    goodnessOfFit=qual
    ploidyFactor=Ploidy
    ploidy=fullPloidy
    caller = "ACEseq"
    gender = sex
    
    write.table( data.frame( tcc, ploidyFactor, ploidy, goodnessOfFit, gender, solution_possible ), tabFileForJson, row.names=FALSE, col.names=TRUE, quote=FALSE, sep='\t' )
    
    write.table(paste0("#tcc:",tcc, "\n#ploidy:",ploidyFactor, "\n#roundPloidy:",fullPloidy, "\n#fullPloidy:",fullPloidy, "\n#quality:",qual, "\n#assumed sex:",sex, ""), importantFile, col.names=FALSE, row.names=FALSE, quote=FALSE )
    write.table( important_sub, importantFile, sep = "\t", row.names = FALSE, quote = FALSE, append=TRUE )
    
    comb$chromosome <- gsub("^X", "23", comb$chromosome)
    comb$chromosome <- gsub("^Y", "24", comb$chromosome)
    comb$chromosome <- as.integer(comb$chromosome)
    
    return(list(comb,fullPloidy))
  })
  
  
  return(resultList)  
  
  # #format data so that no e-x is used and 0.5 is rounded to the next bigger value for start and next lower for end of a segment
  # comb$start	<- as.integer(ceiling(comb$start))
  # comb$end	<- as.integer(floor(comb$end))
  # comb_out   	<- format(comb, scientific = FALSE, trim = TRUE)
  # 
  # write.table(comb_out, paste0(outDir,"/",id,"_comb_pro_extra",round(Ploidy, digits = 3),"_",Purity,".txt"), sep = "\t", row.names = FALSE, quote = FALSE)
  # 
  # important_cols <- c('chromosome', 'start', 'end', 'length', 'tcnMeanRaw', 'tcnMean', 'crest', 'c1Mean', 'c2Mean', 'dhMean', 'dhMax', 'genotype', 'GNL', 'tcnNbrOfHets','minStart', 'maxStart', 'minStop', 'maxStop')
  # important_sub  <- comb_out[,important_cols]
  # 
  # colnames(important_sub) <- c('chromosome', 'start', 'end', 'length', 'covRatio', 'TCN', 'SV.Type', 'c1Mean', 'c2Mean', 'dhEst', 'dhSNPs',  'genotype', 'GNL', 'NbrOfHetSNPs','minStart', 'maxStart', 'minEnd', 'maxEnd' )
  # important_sub 	    <- format(important_sub, scientific = FALSE, trim = TRUE)
  # 
  # qual = sum( important_sub$GNL != 'sub', na.rm=TRUE) / sum(!is.na(important_sub$GNL))
  # importantFile = paste0(outDir,"/",id,"_most_important_info",round(Ploidy, digits = 3),"_",Purity,".txt")
  # 
  # #change parameter names for json conversion output
  # normalContamination= 1-purity
  # goodnessOfFit=qual
  # caller = "ACEseq"
  # gender = sex
  # tabFileForJson = paste0(outDir,"/",id,"_cnv_parameter_",round(Ploidy, digits = 3),"_",Purity,".txt")
  # write.table( data.frame( normalContamination, Ploidy, goodnessOfFit, gender, solution_possible ), tabFileForJson, row.names=FALSE, col.names=TRUE, quote=FALSE, sep='\t' )
  # 
  # write.table(paste0("#purity:",Purity,"\n#ploidy:",Ploidy,"\n#roundPloidy:",fullPloidy,"\n#fullPloidy:",fullPloidy,"\n#quality:",qual,"\n#assumed sex:",sex), importantFile, col.names=FALSE, row.names=FALSE, quote=FALSE )
  # write.table( important_sub,
  #              importantFile,
  #              sep = "\t", row.names = FALSE, quote = FALSE, append=TRUE ) 
  # 
  # return(list(comb,fullPloidy))
}	

#function wrappers to get chromosome wise plots of TCN, dh and BAF
plotChromosomes = function (chrom, dat, comb,  pur, ploi , roundPloi, crestPoints=NULL, geneAnnotations = NA, secondChoicePloidyFilnameAddition="", annotatePlotsWithGenes=F) {
  #don't plot if data frame is empty
  if (nrow(dat)<1)
    return(NULL)
  
  ratio=dat
  
  sel  = which( comb$chromosome == chrom )
  segs = comb[sel,]
  
  if ( is.data.frame(crestPoints) ){	
    sel 	 = which(crestPoints$chromosome==chrom)
    crestSub = crestPoints[sel,]
  }else{
    crestSub = NULL
  }
  sel = which(chrLength$V1==chrom)
  chrL <- chrLength$V2[sel]
  
  
  
  #	maxCov = 2*ploi
  maxCov = max(comb$tcnMean, na.rm= TRUE)
  p1 <- plotTCN( chromosome = chrom, ratio = ratio, seg = segs, Ploidy = ploi, tcc = pur, fullPloidy = roundPloi, chrLen = chrL, ymaxcov=maxCov, svSub=crestSub, ymaxcov_threshold = ymaxcov_threshold, geneAnnotations=geneAnnotations, unconditionalGeneLabeling=T, annotatePlotsWithGenes=annotatePlotsWithGenes) + labs(x=NULL)
  p2 <- plotDHmeans( seg = segs, chrLen = chrL ) + theme( axis.text.x=element_blank() )
  X = which( (ratio$betaN > 0.3) & (ratio$betaN < 0.7) )
  p3 <- plotRawBAF( ratio = ratio[X,], seg=segs, chrLen = chrL )
  plotTitle <- textGrob( paste0(ID,"_chr_",chrom," Ploidy=",roundPloi,", corr=",round(ploi,digits=3),", Tumor_cell_content=",round(pur,digits=3)) )
  p = arrangeGrob(plotTitle, p1, p2, p3, nrow=4, heights=c(1,7,7,7))

  fileName=paste0(outfile,"_",round(ploi,digits=3),"extra_",round(pur,digits=3),"_",chrom,secondChoicePloidyFilnameAddition,".png")
  ggplot2::ggsave( fileName, p, width=15, height=9, type='cairo')
  
}  


#function wrapper to get genome wide plot of TCN, dh and BAF
plotAll <- function(dat, comb, ploi, pur, roundPloi, chrCount, secondChoicePloidyFilnameAddition="", index) {
  
  chrL = sum( as.numeric(chrLength[1:chrCount,2]) )
  #	maxCov = 3*ploidy
  maxCov = max(comb$tcnMean, na.rm=TRUE)
  
  xoff  = 0
  xoffsets = xoff
  xtot = chrL/10
  
  #adjust coordinates so plots can be made from single dataframe with single command
  for ( chr in seq_len(chrCount) ) {
    
    sel = which(comb$chromosome==chr)
    comb$start[sel] <- comb$start[sel]+xoff
    comb$end[sel]   <- comb$end[sel]+xoff
    
    #division by 10 done in function		
    dat[[chr]]$start <- dat[[chr]]$start+xoff
    dat[[chr]]$end   <- dat[[chr]]$end+xoff
    dat[[chr]]$SNP   <- dat[[chr]]$SNP+xoff
    
    xoff = xoff + chrLength[chrLength$V1==chr,2] 
    xoffsets = append( xoffsets, xoff/10 )
  }
  #combine lists into single data.frame to 
  dat <- do.call(rbind, dat)
  gc()
  
  dat <- dat[,c('start', 'end', 'SNP', 'betaT', 'betaN', 'copyT', 'GNL', 'haplotype' )]
  X = which((dat$betaN > 0.3) & (dat$betaN < 0.7))
  
  #plot
  p1 <- plotTCN( chr, dat, comb, ploi, pur, roundPloi, chrL, maxCov, plots='all', ymaxcov_threshold = ymaxcov_threshold )
  p2 <- plotDHmeans( comb, chrL, plots='all' )
  p3 <- plotRawBAF( dat[X,], comb, chrL, plots='all' )

    #limit plots to TCN [ymaxcov_threshold] to avoid displaying high level amplifications
    if (maxCov>ymaxcov_threshold+2){
        maxCov = ymaxcov_threshold
    }


  #add chromosome labels and borders
  labels.data 	   <- data.frame(xPos=chrLength[1:chrCount,2] / 20 + xoffsets[1:length(xoffsets) -1] )
  labels.data$xPos   <- labels.data$xPos/xtot
  labels.data$maxCov <- replicate(nrow(labels.data), maxCov)
  labels.data$chr    <- as.character(chrNames)
  
  hlinesDH <- geom_hline( yintercept= c(0, 0.2, 0.4, 0.6, 0.8, 1), col="lightgray", lty="dotted", lwd=0.4)
  vlines   <- geom_vline( xintercept= xoffsets[2:length(xoffsets)]/xtot, col="#000000", lwd = 0.2 )
  
  p1 <- p1 + geom_hline( yintercept=seq(0, maxCov+0.8, 1), col='lightgray', lty='dotted', lwd=0.4 )
  p1 <- p1 + vlines + labs(x=NULL) + theme( axis.text.x=element_blank() )
  p1 <- p1 + geom_text( data=labels.data,aes( x=xPos, y=maxCov+0.8, label=chr),size=10 ) 
  
  p2 <- p2 + hlinesDH 
  p2 <- p2 + vlines + theme( axis.text.x=element_blank() )
  
  p3 <- p3 + hlinesDH
  p3 <- p3 + vlines + labs(x=NULL) + theme( axis.text.x=element_blank() )
  
  #combine all plots into single object and save
  plotTitle <- textGrob( paste0(ID,"_Ploidy=",roundPloi,", corr=",round(ploi,digits=3),", Tumor_cell_content=",round(pur,digits=3),", sex=",sex) )
  p = arrangeGrob(plotTitle, p1, p2, p3, nrow=4, heights=c(1,7,7,7))
  
  
  fileName= paste0( outfile, "_", round(ploi,digits=3), "_", round(pur,digits=3), "_ALL", secondChoicePloidyFilnameAddition, ".png" )
  ggplot2::ggsave( fileName, width=20, height=12, p , type='cairo')
  
  
  # if (index == 1) {
  #   # Plot combined 'coverage' and 'rawBAF' (only once, not the same plot for all pp solutions)
  #   chrLengthTab = chrLength
  #   colnames(chrLengthTab)  <- c("chromosome", "length", "info")
  #   chrLengthTab$chromosome <- as.numeric(chrLengthTab$chromosome)
  #   chrLengthTab <- chrLengthTab[order(chrLengthTab$chromosome),]
  #   plotDir = paste0(outDir,"/plots")
  #   sub_order_file = read.table(file = paste0(plotDir,"/all_corrected.txt.gz"), sep="\t", header = T)
  #   
  #   coordinates <- adjustCoordinates( chrLengthTab, sub_order_file )
  #   coverageTab <- coordinates$coverageTab
  #   chromosomeBorders <- coordinates$chromosomeBorders
  #   
  #   coverageTab = coverageTab[coverageTab$chromosome %in% seq(chrCount),]
  #   coverageTab$start = coverageTab$start/1000000
  #   
  #   coveragePlot = ggplot( coverageTab, aes(start, log2(covR) ) )  +
  #     geom_point(size=0.1) +
  #     geom_text( data=labels.data, aes( x=xPos*max(coverageTab$start), y=3.8, label=chr),size=4 ) +
  #     geom_hline(yintercept=c(-4,-3,-2,-1,1,2,3,4), col="#C0C0C0", lty="dotted", lwd=0.7) +
  #     geom_hline(yintercept=0, col="red", lwd=0.6) +
  #     geom_vline( xintercept= chromosomeBorders[seq(chrCount)+1]/1000000, col="#000000", lwd = 0.2 ) +
  #     xlab("genomic coordinate (MB)") + ylab("log2 corrected normalized coverage ratio") +
  #     ylim(c(-4,4)) + theme_bw()  +
  #     theme( axis.title = element_text(size=9), legend.position="none", panel.grid=element_blank(), panel.background=element_blank(), panel.margin=unit(c(0,0,0,0), 'mm') )
  #   
  #   plotTitle <- textGrob( paste0(ID,", sex=",sex, ""))
  #   p = arrangeGrob(plotTitle, coveragePlot, p3, nrow=3, heights=c(1,7,7))
  #   fileName = paste0(plotDir,"/",ID,"_CovBaf.png" )
  #   ggplot2::ggsave( fileName, p, width=15, height=7, type='cairo')
  # }  
}


# get segments from RData file, if ACEseq_Rdata parameter was given
if (exists("ACEseq_Rdata")) {
  if (!file.exists(ACEseq_Rdata)) {
    stop(paste0("Did not find ACEseq data file ",ACEseq_Rdata))
  }
  lnames = load(ACEseq_Rdata)
  segments = ACEseq.content
} else {
  # otherwise, read in given segments file
  segments = read.table(segments, header = T, sep = "\t", stringsAsFactors = F)
}



#read data and set variables
if (crest_YN == "yes") {
  crest <- try( read.table(crestFile, sep = "\t", header = FALSE, as.is = TRUE, stringsAsFactors = TRUE)[1:6], silent=TRUE )
  if ( is.data.frame(crest) ){
    colnames(crest) = c("chromosome", "start", "end", "length", "type", "chr2")
    crestAll = data.frame(crest)
  }else{
    crest=NULL
  }
}else{
  crest = NULL
}
  

sel = which(segments$chromosome == "X")
segments$chromosome[sel] = 23
sel = which(segments$chromosome == "Y")
segments$chromosome[sel] = 24
rm(sel)

segAll = data.frame(segments) 
combi = segAll 
  
chr = read.table(chrLengthFile, header = FALSE, as.is = TRUE)
chrLength = data.frame(chr)
chrLength$V1 <- gsub('chr','',chrLength$V1)

sel = which(chrLength$V1 == "X")
chrLength$V1[sel] = 23
sel = which(chrLength$V1 == "Y")
chrLength$V1[sel] = 24

# sex = read.table(file_sex, header=FALSE, stringsAsFactors=FALSE)[,1]
if (sex == "male" | sex == 'klinefelter') {
  chromosomes = c(1:24)
  chrCount = 24
  chrNames = c(1:22, 'X','Y')
} else if (sex == "female") {
  chromosomes = c(1:23)
  chrCount = 23
  chrNames = c(1:22, 'X')
}
  
pp = read.table(pp, sep = "\t", header = TRUE, as.is = TRUE, stringsAsFactors = TRUE, comment.char = '#') # pp stands for ploidy and purity
full_Ploidies = pp[, 1]		#rounded ploidy values

# maxChrCount <- max( as.numeric( system( paste( "tabix -l", SNPfile ) ,intern=TRUE ) ) ) 
maxChrCount <- chrCount
if (chrCount > maxChrCount) {
  cat("Warning: maxChrCount is not equal to chrCount, possible loss of chromosome!!\n")
  #	chrCount <- maxChrCount
}



#read and complete SNP data and segments and create plots
# colNamesData <- c( "chromosome", "SNP", "start", "end", "crest", "copyT", "covT", "meanTCN", "betaT","betaN", 
                   # "Atumor", "Btumor", "Anormal", "Bnormal", "haplotype", "map" )
# chromosome      position        baf     tumorCov        controlCov      tumor_alt_freq  control_alt_freq
# transformed colNames:
# "chromosome", "SNP", "betaT", "covT", "covN", "Btumor", "Bnormal"
# add these cols to cnvkit BAF file:
# "start", "end", "crest", "copyT", "meanTCN", "betaN", "Atumor", "Anormal", "haplotype", "map"
colNamesData <- c( "chromosome", "SNP", "betaT", "covT", "covN", "Btumor", "Bnormal" )

  
for( index in seq_len( nrow(pp) ) ) {
  # index = 1
  cat(paste0("plotting ",index,"/",nrow(pp),"\n\n"))
  
  ploidy      = as.numeric(pp[index, 2])
  purity      = as.numeric(pp[index, 3])

  #Read and complete data; get chromsome wise and genome wide plot
  tmp.list <- cnvkit_completeSeg( comb = combi, Ploidy = ploidy, Purity = purity, id = ID, solution_possible=nrow(pp) )
  lapply(seq_along(tmp.list), function(i) {
    secondChoicePloidyFilnameAddition = ""
    tmp = tmp.list[[i]]
    combi.tmp <- tmp[[1]]
    roundPloidy = tmp[[2]]
    
    if (i>1) {
      cat("Processing second choice fullPloidy...\n")
      secondChoicePloidyFilnameAddition = paste0(".fullPloidy",roundPloidy)
    }
    
    sel = which(combi.tmp$chromosome == "X")
    combi.tmp$chromosome[sel] = 23
    sel = which(combi.tmp$chromosome == "Y")
    combi.tmp$chromosome[sel] = 24
    
    # dataList=NULL
    # if (index==1) {
      # dataList = lapply( 1:chrCount, function(chr){
      dataList = lapply( chrNames, function(chr){
        cat( "Reading chr ", chr," from ", SNPfile, "...\n" )
        dataList.chr <- try( read.table( pipe( paste( "tabix", SNPfile, chr ) ), header=FALSE, sep='\t', stringsAsFactors = F ), silent=TRUE )
        
        
        if ( is.data.frame(dataList.chr)  ){
          colnames( dataList.chr ) = colNamesData
          
          dataList.chr[dataList.chr$chromosome == "X","chromosome"] = "23"
          dataList.chr[dataList.chr$chromosome == "Y","chromosome"] = "24"
          
          # add these cols to cnvkit BAF file:
          # "start", "end", "crest", "copyT", "meanTCN", "betaN", "Atumor", "Anormal", "haplotype", "map"
          
          dataList.chr$start = dataList.chr$SNP
          dataList.chr$end = dataList.chr$SNP
          dataList.chr$copyT = NA
          
          selMatch <- findOverlaps( makeGRangesFromDataFrame(dataList.chr),
                                    makeGRangesFromDataFrame(combi.tmp) )
          snpHits <- queryHits(selMatch)
          segmentHits <- subjectHits(selMatch)
          
          dataList.chr$start[snpHits] = combi.tmp$start[segmentHits]
          dataList.chr$end[snpHits] = combi.tmp$end[segmentHits]
          dataList.chr$copyT[snpHits] = combi.tmp$tcnMeanRaw[segmentHits]
          
          dataList.chr$crest = NA
          dataList.chr$meanTCN = dataList.chr$covT
          dataList.chr$Anormal = dataList.chr$covN - dataList.chr$Bnormal
          dataList.chr$Atumor = dataList.chr$covT - dataList.chr$Btumor
          dataList.chr$betaN = dataList.chr$Bnormal / dataList.chr$covN
          dataList.chr$haplotype = 1
          dataList.chr$map = "mappable"
          
          dataList.chr
        }
        else{
          cat(chr," not found in ", SNPfile, "skipping!\n")
          data.frame( matrix(vector(), 0, length(colNamesData), dimnames=list(c(), colNamesData)), stringsAsFactors=F)
        }
      })
    # }
    
    
    # save.image("TRASH.RData")
    # load("/icgc/dkfzlsdf/analysis/hipo/hipo_021/results_per_pid_CNVs_TOP-ART/exome/H021-ZC4J4E/roddyExecutionStore/exec_181112_14300998_warsow_cnvkit/TRASH.RData")
    
    dataList.tmp = lapply( 1:chrCount, function(chr){
      cat("Plotting chromosome ",chr, "...\n")
      dataList.chr <- completeSNP( chr, dataList[[chr]], ploidy, purity, roundPloidy)
      plotChromosomes( chrom = chr, dat = dataList.chr, comb = combi.tmp, pur = purity, ploi = ploidy, 
                       roundPloi = roundPloidy, crestPoints=crest, geneAnnotations = geneAnnotations,
                       annotatePlotsWithGenes=annotatePlotsWithGenes)
      dataList.chr
    } )
    
    gc()
    
    
    #genome wide plot
    plotAll(dat = dataList.tmp, comb=combi.tmp, ploi = ploidy, pur = purity, roundPloi = roundPloidy, chrCount = chrCount, secondChoicePloidyFilnameAddition=secondChoicePloidyFilnameAddition, index=index)
    #remove tmp data.frame to free memory and use garbage collection
    dataList.tmp <- NULL
    tmp <- NULL
    
    gc()    
  })
  
  
  
}


