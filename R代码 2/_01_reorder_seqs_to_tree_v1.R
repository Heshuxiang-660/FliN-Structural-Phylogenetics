#######################################################
# 2025-06-13:
#
# Helping Siyuan with his adhesin dataset
#
# First goal: put sequence alignment in tree-tip order
# for better viewing of both.
# 
#######################################################

install_cmds='
install.packages("ape")
install.packages("seqinr")
install.packages("rvest")
install.packages("rexpokit")
install.packages("cladoRcpp")
install.packages("phytools")
install.packages("openxlsx")
install.packages("queryup")

library(devtools)
devtools::install_github(repo="nmatzke/BioGeoBEARS")

if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install("msa")
BiocManager::install("ginmappeR")

' # END installs

library(ape)
library(msa)
library(seqinr)
library(BioGeoBEARS)
library(rvest) # for html_table()
library(phytools) # for midpoint.root
library(openxlsx) # for read.xlsx
library(ginmappeR)
library(queryup)
library(rentrez)  # for rentrez::entrez_fetch(db="protein", id=MotA_seq_ids[1:170], rettype="fasta")


# Copy to str2phy
#sourceall("/GitHub/bioinfRhints/Rsrc/")
#source("/GitHub/bioinfRhints/Rsrc/protein_bioinf_v1.R") # for firstword
sourceall("~/GitHub/str2phy/Rsrc/")

# Just for "linecount", not very important
#source("~/GitHub/bioinfRhints/R/_genericR_v3.R")

wd = "~/GitHub/str2phy/ex/FliN/2026-09-30_257_FliN/"
setwd(wd)


# Load the alignment
fastafn = "FliMN_C_strict_core_aligned.faa"
seqs = read_FASTA_safe(fastafn, type="AA")

# Load the tree
trfn = "FliMN_C_strict_core_aligned.faa.treefile_Ladderized.newick"
tr = read.tree(trfn)  # reads Newick format

# Plot the tree
plot(tr, show.tip.label=FALSE)

# This tree looks unrooted, let's play with it in FigTree
# Let's do it in R

tr2 = midpoint.root(tree=tr)
tr3 = ladderize(tr2, right=FALSE)
tr4 = read.tree(file="", text=write.tree(tr3,file=""))
plot(tr4, show.tip.label=FALSE)


tiplabels = tr4$tip.label
tiplabels

seqlabels = names(seqs)


# Put the sequence alignment in the order of the tree tips
trorder = match(x=tiplabels, table=seqlabels)
TF = is.na(trorder)
sum(TF)
# This is the number of tree tip labels that did not match in the sequence labels

head(sort(tiplabels))
head(sort(seqlabels))

# Fix weird characters
# RUN FIXNAMES
seqlabels = gsub(pattern="\\[", replacement="_", x=seqlabels, ignore.case=TRUE)
seqlabels = gsub(pattern="\\]", replacement="_", x=seqlabels, ignore.case=TRUE)
seqlabels = gsub(pattern=" ", replacement="_", x=seqlabels, ignore.case=TRUE)
seqlabels = gsub(pattern="\\\\", replacement="_", x=seqlabels, ignore.case=TRUE)
seqlabels = gsub(pattern="\\/", replacement="_", x=seqlabels, ignore.case=TRUE)
seqlabels = gsub(pattern="\\:", replacement="_", x=seqlabels, ignore.case=TRUE)

trorder = match(x=tiplabels, table=seqlabels)
trorder
TF = is.na(trorder)
sum(TF)

tiplabels[TF] 

#seqlabels[grepl(pattern="Isoptericola",x=seqlabels)]
#tiplabels[TF] = "Isoptericola_sp._CG_20_1183_Adh8_AF-A0A2T0XXQ1_50-372"

trorder = match(x=tiplabels, table=seqlabels)
TF = is.na(trorder)
sum(TF)
seqs4 = seqs[rev(trorder)]

head(names(seqs4))
head(tiplabels)


write.FASTA(seqs4, file="FliMN_C_strict_core_aligned.faa_reorder.fasta")
write.tree(tr4, file="tr4.newick")

#######################################################
# Plot the tree, with bootstraps as edge labels,
# to a PDF, and open PDF
#######################################################
pdffn = "tr4.pdf"
pdf(file=pdffn, width=12, height=18)

plot(tr4, cex=0.5)
nodenums = (length(tr4$tip.label)+1):(length(tr4$tip.label)+tr$Nnode)
nodenums

# Get the branch numbers for each node number
tr4table = prt(tr4)
edgenums = tr4table$parent_br[nodenums]

edgelabels(text=tr4$node.label, edge=edgenums, adj=c(0.5,0.0), frame="none", bg="none", cex=0.5)
dev.off()
cmdstr = paste0("open ", pdffn)
system(cmdstr)

# Visual check, top sequence in alignment now match the top of the tree PDF

# Let's trim the alignment with trimal program, in Terminal (not R)
trimal_cmds = '
cd ~/GitHub/str2phy/ex/adhesins_Siyuan/2025-06_3di_iqtree/
trimal -in 4NI6+5U5O_Adh_famsa_reorder.fasta -out 5U5O_Adh_famsa_reorder_trim35.fasta -gt 0.35 -keepheader
'



#######################################################
# Another handy trick, BEFORE iqtree etc.
#######################################################
# Just an example to show fixnames
sorted_seqnames = sort(names(seqs))
sorted_seqnames_fixed = fixnames(sorted_seqnames)

cbind(sorted_seqnames, sorted_seqnames_fixed)
