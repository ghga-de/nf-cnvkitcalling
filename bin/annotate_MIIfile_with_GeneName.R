
library(getopt)

spec <- matrix(c(   'most_important_info_file',         'i', 1, "character",
                    'segments_file',                    's', 1, "character",
                    'gene_filter_file',                 'f', 2, "character",
                    'outfile',                          'o', 1, "character",
                    'outfile_filteredForTargetGenes',   'x', 2, "character",
                    'ignoreY',                          'y', 2, "integer"
), ncol = 4, byrow = TRUE)
opt = getopt(spec);
for(item in names(opt)){
  assign( item, opt[[item]])
}


data.mii = read.table(most_important_info_file, header=TRUE, sep="\t")
data.segments = read.table(segments_file, header=TRUE, sep="\t")
if (exists("gene_filter_file")) {
  data.targetGenes = as.character(read.table(gene_filter_file, header=F, sep="\t")[,1])
}

if (exists("ignoreY") && ignoreY == 1) {
  data.segments = data.segments[data.segments$chromosome!="Y",]
}

if (nrow(data.mii) != nrow(data.segments)) {
  stop("Unequal number of entries in segments file and mostiImportantInfo file!")
}

data.segments$chromosome = as.character(data.segments$chromosome)
data.segments[data.segments$chromosome=="X","chromosome"] = "23"
data.segments[data.segments$chromosome=="Y","chromosome"] = "24"
data.segments$chromosome = as.integer(data.segments$chromosome)
data.segments$gene = as.character(data.segments$gene)

data.mii$chromosome = as.character(data.mii$chromosome)
data.mii[data.mii$chromosome=="X","chromosome"] = "23"
data.mii[data.mii$chromosome=="Y","chromosome"] = "24"
data.mii$chromosome = as.integer(data.mii$chromosome)

data.merged = merge(data.mii, data.segments[,c("chromosome","start","end","gene")], by=c("chromosome","start","end"))
data.merged$chromosome = as.integer(data.merged$chromosome)
data.merged = data.merged[order(data.merged$chromosome,data.merged$start),]

data.merged[data.merged$chromosome==23,"chromosome"] = "X"
data.merged[data.merged$chromosome==24,"chromosome"] = "Y"



data.merged$geneUnique = sapply(data.merged$gene, function(x) {
  genes = unlist(strsplit(x,","))
  genes = unique(genes)
  genes = sort(genes)
  genes = paste(genes, collapse = ",")
  return(genes)
  })

if (exists("data.targetGenes")) {
  segments_with_targetGene = as.integer(sapply(data.merged$geneUnique, function(x) {
    genes = unlist(strsplit(x,","))
    if (length(base::intersect(genes,data.targetGenes))>0) {
      return (1)
    } else {
      return (0)
    }
  }))
  data.merged$TargetGene = sapply(data.merged$geneUnique, function(x) {
    genes = unlist(strsplit(x,","))
    foundTargetGenes = base::intersect(genes,data.targetGenes)
    if (length(foundTargetGenes)>0) {
      return (paste(foundTargetGenes, collapse = ","))
    } else {
      return (NA)
    }
  })
}

if (nrow(data.mii) != nrow(data.merged)) {
  stop("Unequal segments in segments file and mostiImportantInfo file!")
}

write.table(data.merged, file = outfile, quote = F, sep = "\t", row.names = F, col.names = T)

if (exists("outfile_filteredForTargetGenes")) {
  data.merged.filtered = data.merged[!is.na(data.merged$TargetGene),]
  write.table(data.merged.filtered, file = outfile_filteredForTargetGenes, quote = F, sep = "\t", row.names = F, col.names = T)
}

