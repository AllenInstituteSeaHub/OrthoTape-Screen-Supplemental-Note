
# if (!require("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")
# 
# BiocManager::install(version="devel")
# BiocManager::install("crisprScore")



# if (!requireNamespace("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")
# BiocManager::install("DNABarcodes")


library(openxlsx)

library(ggplot2)

library(readr)
library(stringr)
library(dplyr)
library(tidyr)

library(DNABarcodes)
library(Biostrings)
library(crisprScore)


#Designing pegRNA library for orthoTAPE

setwd("~/") #if running on molly's laptop lol



#################################################################################################################################################################################################################################

#Read in all, sourced by emily and me!
#each is 20 or 21 /without/ a PAM. we are ignoring the original PAM site.

candidate_spacers.all <- read.xlsx("OneDrive - Allen Institute/SEAHUB/Analysis_Data/DesignLibs/20250422_newmonomers/input_candidate_pegRNA_spacers.xlsx", sheet = 1)

#5/19/25 update - now there are 352 from deep deep, instead of original 200

#Make the IDs have consistent _ rather than _ or -

candidate_spacers.all$Name.ID <- gsub("/-", "_", candidate_spacers.all$Name.ID)


#If the spacer is 21 bp, trim off the first bp. It is almost definitely a G that is appended to a 20 bp endogenous sequence

candidate_spacers.all$Spacer.Sequence <- gsub(" ", "", candidate_spacers.all$Spacer.Sequence)
candidate_spacers.all$Spacer.Sequence.trimmedto20 <- ifelse(nchar(candidate_spacers.all$Spacer.Sequence) == 21, substr(candidate_spacers.all$Spacer.Sequence, 2, 21), toupper(candidate_spacers.all$Spacer.Sequence))

#how many are duplicated?
length((candidate_spacers.all$Spacer.Sequence.trimmedto20))
length(unique(candidate_spacers.all$Spacer.Sequence.trimmedto20))


#####Keep the first occurrence of any duplicated spacers #######

candidate_spacers.nofilt <- candidate_spacers.all %>%
  distinct(Spacer.Sequence.trimmedto20,.keep_all = TRUE)


#check this worked
length((candidate_spacers.nofilt$Spacer.Sequence.trimmedto20))
length(unique(candidate_spacers.nofilt$Spacer.Sequence.trimmedto20))

#How many spacers: There are currently 336 unique spacers!


####

### What is their GC content? 



candidate_spacers.nofilt$originalspacer.GCcontent <- (stringr::str_count(candidate_spacers.nofilt$Spacer.Sequence.trimmedto20, "[GC]") / nchar(candidate_spacers.nofilt$Spacer.Sequence.trimmedto20)) * 100

summary(candidate_spacers.nofilt$originalspacer.GCcontent)

candidate_spacers.nofilt <- subset(candidate_spacers.nofilt, originalspacer.GCcontent < 80)

length(unique(candidate_spacers.nofilt$Spacer.Sequence.trimmedto20))

#How many spacers: There are currently 113 unique spacers, all with less than 80% GC content


#### How many have homopolymer stretches?

#Check homopolymer of 4mTAPE

candidate_spacers.nofilt$spacer_homopolymer <- grepl("(A{5}|C{5}|G{5}|T{4})", candidate_spacers.nofilt$Spacer.Sequence.trimmedto20)

candidate_spacers <- subset(candidate_spacers.nofilt, spacer_homopolymer == FALSE)

length(unique(candidate_spacers$Spacer.Sequence.trimmedto20))

#How many spacers: There are currently 476 unique spacers, all with 4 or less homoploymers of AGC, or 3 or less of T


#################################################################################################################################################################################################################################
#Quickly rate gRNA quality score

####ON TARGET
# CRISPRater from crisprScore
#The CRISPRater algorithm is an on-target efficiency method for the SpCas9 nuclease (Labuhn et al. 2018). 
#It generates a probability (therefore a score between 0 and 1) that a given sgRNA will cut at its intended target. Only the 20bp spacer sequence is required.
#1 is better

candidate_spacers$ontarget.Labuhn2018 <- getCRISPRaterScores(candidate_spacers$Spacer.Sequence.trimmedto20)$score


summary(candidate_spacers$ontarget.Labuhn2018)

#There are none that look really bad (minimum is 0.52). I think we are okay to keep as is!






#################################################################################################################################################################################################################################

###Convert to design 3
# based on emily's rules


#get the OG 14 - the last 17 nt of a spacer and then trim off the last 3 of that

candidate_spacers$design3_spacerlast17 <- substr(candidate_spacers$Spacer.Sequence.trimmedto20, nchar(candidate_spacers$Spacer.Sequence.trimmedto20) - 16, nchar(candidate_spacers$Spacer.Sequence.trimmedto20))

candidate_spacers$design3_spacerfirst14 <- substr(candidate_spacers$design3_spacerlast17, 1, nchar(candidate_spacers$design3_spacerlast17) - 3)

#convert the 5 and 6 to GG. this will prepare the bp 4 5 6 to be the PAM. VARIES BY MOMNOMER, isnt just TGG.

candidate_spacers$design3_monomer <- paste0(
  substr(candidate_spacers$design3_spacerfirst14, 1, 4),     # First 4 characters
  "GG",                  # Replacement
  substr(candidate_spacers$design3_spacerfirst14, 7, 14)     # Characters 7 to 14
)

#draw 4 5 6 as the PAM

candidate_spacers$design3_pam <- substr(candidate_spacers$design3_monomer, 4, 6)

#end sequence had to be as long as the RTT! so, we are going to make it a full 14, to make sure it properly overlaps all our variations
candidate_spacers$design3_endseq <- substr(candidate_spacers$design3_monomer, 1, 14)


#pick your key, always have the first nucleotide be "G" so that you don't have to worry about 

candidate_spacers$design3_key <- "GGA"


#what is the 20 bp pegrna spacer?

candidate_spacers$design3_pegrnaspacer <- paste0(candidate_spacers$design3_key, candidate_spacers$design3_monomer, substr(candidate_spacers$design3_monomer, 1,3))

#from this monomer, generate 3mTAPE


candidate_spacers$design3_3mTAPE <- paste0(candidate_spacers$design3_key,candidate_spacers$design3_monomer, candidate_spacers$design3_monomer, candidate_spacers$design3_monomer, candidate_spacers$design3_endseq )

table(nchar(candidate_spacers$design3_3mTAPE))

#They all should be 59 bp long! (14*4 + 3)



#################################################################################################################################################################################################################################

###Convert to haedong
# based on emily's rules
# ideally these work on 21 bp spacers
# however, not all of ours are 21
# so, instead of trying to track down the 21st, let's just add a G as the first in the key (so it's always the initializing G in the pegRNA anyways)
# also, to make this generic for 20 bp original spacers, i modified emily's designs a bit


#take the original spacer's last 10

candidate_spacers$design6_spacerlast10 <- substr(candidate_spacers$Spacer.Sequence.trimmedto20, nchar(candidate_spacers$Spacer.Sequence.trimmedto20) - 9, nchar(candidate_spacers$Spacer.Sequence.trimmedto20))

#put a TGG pam on the front
#CHANGED THIS FROM DEFAULT CGG TO DEFAULT TGG, BASED ON JAY'S REC WE STICK WITH WHAT WE KNOW!!!!this paper says CGG is better https://pmc.ncbi.nlm.nih.gov/articles/PMC4262738/

candidate_spacers$design6_PAMand10 <- paste0("TGG", candidate_spacers$design6_spacerlast10)

#take the last 3 and put those on the front too
candidate_spacers$design6_3andPAMand10 <- paste0(substr(candidate_spacers$Spacer.Sequence.trimmedto20, nchar(candidate_spacers$Spacer.Sequence.trimmedto20) - 2, nchar(candidate_spacers$Spacer.Sequence.trimmedto20)), candidate_spacers$design6_PAMand10)

#now it is 16

# remove the last 3, now should be a 13 bp monomer


candidate_spacers$design6_13bpmonomer <- substr(candidate_spacers$design6_3andPAMand10, 1, nchar(candidate_spacers$design6_3andPAMand10) - 3)


#for the key, take the original spacer's first 3 and add a G+thefirst3 as the 4 bp key

candidate_spacers$design6_key <- paste0("G", substr(candidate_spacers$Spacer.Sequence.trimmedto20, 1, 3))

#for the pegRNA, it should be  key + monomer + last 3

candidate_spacers$design6_pegrnaspacer <- paste0(candidate_spacers$design6_key, candidate_spacers$design6_13bpmonomer, substr(candidate_spacers$Spacer.Sequence.trimmedto20, nchar(candidate_spacers$Spacer.Sequence.trimmedto20) - 2, nchar(candidate_spacers$Spacer.Sequence.trimmedto20)))





#convert into 3mTAPE - vary the NGG?


#end seq - assuming rules are the same? going to jus tmake it a full monomer, to cover all of our bases
candidate_spacers$design6_endseq <- substr(candidate_spacers$design6_13bpmonomer, 1, 13)

candidate_spacers$design6_3mTAPE <- paste0(candidate_spacers$design6_key,candidate_spacers$design6_13bpmonomer, candidate_spacers$design6_13bpmonomer, candidate_spacers$design6_13bpmonomer, candidate_spacers$design6_endseq )

#QC 
table(nchar(candidate_spacers$design6_3mTAPE))

#all are 56 bp long! 4+(4*13)



#################################################################################################################################################################################################################################
###Convert it to DESIGN-1!
# this is the sheet
# based on emily's style guide


#take the original spacer's middle 10-17 (8 total)




candidate_spacers$design1_tenthruseventeen <- substr(candidate_spacers$Spacer.Sequence.trimmedto20, nchar(candidate_spacers$Spacer.Sequence.trimmedto20) - 10, nchar(candidate_spacers$Spacer.Sequence.trimmedto20)-3)


## Copy the nt from last 3 positions and put them in locations 1-3, and add a PAM  TGG [FOR CHOI'S, HE USED TGG. CGG MAYBE MORE EFFECTIVE AS BASE DESIGN, BUT LET'S STICK WITH WHAT WE KNOW]. 


candidate_spacers$design1_finalmonomer <- paste0(substr(candidate_spacers$Spacer.Sequence.trimmedto20, 
              nchar(candidate_spacers$Spacer.Sequence.trimmedto20) -2, nchar(candidate_spacers$Spacer.Sequence.trimmedto20)),
       "TGG", #changed it to our original PAMs!!!
       candidate_spacers$design1_tenthruseventeen)

#nchar(candidate_spacers$design1_finalmonomer)
#candidate_spacers$design1_finalmonomer[1]



#what is the 20 bp pegrna spacer?

candidate_spacers$design1_pegrnaspacer <- paste0("GGA", candidate_spacers$design1_finalmonomer, substr(candidate_spacers$design1_finalmonomer, 1,3))

candidate_spacers$design1_key <- "GGA"

#end seq - assuming rules are the same? going to make this 14 bp to cover all of our bases
candidate_spacers$design1_endseq <- substr(candidate_spacers$design1_finalmonomer, 1, 14)

candidate_spacers$design1_3mTAPE <- paste0("GGA",candidate_spacers$design1_finalmonomer, candidate_spacers$design1_finalmonomer, candidate_spacers$design1_finalmonomer, candidate_spacers$design1_endseq )

#QC 
table(nchar(candidate_spacers$design1_3mTAPE))

#All should be 59 bp long! 3+(4*14)


#Design the spacer for the pegRNA!!

#QC double check initializing G on the pegRNA




table(substr(candidate_spacers$design6_pegrnaspacer, 1,1) == "G")
table(substr(candidate_spacers$design3_pegrnaspacer, 1,1) == "G")
table(substr(candidate_spacers$design1_pegrnaspacer, 1,1) == "G")



###########################################################################
#### Design pegRNA RTT/PBS!! We could vary RTT/PBS based on epegRNA designs + anzalone et al?


##STANDARD PEGRNA

#Choi 2022 used 13 bp RTT and 13 bp PBS

#RTT and PBS overlap heavily, and only have 1 bp shifted
#THey are perfect reverse complements of what's in the monomer

#RTTrc choi     TGATGGTGAGCAC
#SpacerF     GGATGATGGTGAGCACGTGA
#PBSrc choi      GATGGTGAGCACG

#### RTT DEEP DIVE ####

#They thought the RTT was 9 bp, but it's actually 13 = 9 bp RTT + 4 bp end-of-gRNA-scaffold!!!

#to note,Choi 2022 RTT is perfect revcomp match to the TAPE, Troy/10xpegRNA have a 1 bp SNV in the RTT (since they used liu lab gRNA scaffold)
#this is good, as it can reduce self-complementarity

#10xarray RT Template GT!C!CTCACCATCA
#Choi's RT Template   GT G CTCACCATCA
#Corresponding TAPE   GT G CTCACCATCA



#Get the revcomp of all of the pegRNA-spacers


dna_set.design1_pegrnaspacer <- DNAStringSet(candidate_spacers$design1_pegrnaspacer)
revcomp_set.design1_pegrnaspacer <- reverseComplement(dna_set.design1_pegrnaspacer)
candidate_spacers$design1_pegrnaspacer_revcomp <- as.character(revcomp_set.design1_pegrnaspacer)


dna_set.design3_pegrnaspacer <- DNAStringSet(candidate_spacers$design3_pegrnaspacer)
revcomp_set.design3_pegrnaspacer <- reverseComplement(dna_set.design3_pegrnaspacer)
candidate_spacers$design3_pegrnaspacer_revcomp <- as.character(revcomp_set.design3_pegrnaspacer)


dna_set.design6_pegrnaspacer <- DNAStringSet(candidate_spacers$design6_pegrnaspacer)
revcomp_set.design6_pegrnaspacer <- reverseComplement(dna_set.design6_pegrnaspacer)
candidate_spacers$design6_pegrnaspacer_revcomp <- as.character(revcomp_set.design6_pegrnaspacer)




#CURRENTLY DOING A 13 BP RTT!!!!!!!
#RTT is bp 4-16(?) of the spacer, and then revcomp
#substr("GGATGATGGTGAGCACGTGA", 4, 16)
#as.character(reverseComplement(DNAString(substr("GGATGATGGTGAGCACGTGA", 4, 16))))


# substr("TCACGTGCTCACCATCATCC", 5, 17)

#check it, and mine is CORRECT against a 13 bp RTT, with Choi's original design, which includes the last 4 bp
#we could also just short it to 9!!!

candidate_spacers$design1_RTT <- tolower(substr(candidate_spacers$design1_pegrnaspacer_revcomp, 5, 17))
candidate_spacers$design3_RTT <-  tolower(substr(candidate_spacers$design3_pegrnaspacer_revcomp, 5, 17))
candidate_spacers$design6_RTT <-  tolower(substr(candidate_spacers$design6_pegrnaspacer_revcomp, 4, 16)) #5/20 emily and molly fixed this



#PBS is bp 5-17(?) of the spacer, and then revcomp
#substr("GGATGATGGTGAGCACGTGA", 5, 17)
#as.character(reverseComplement(DNAString(substr("GGATGATGGTGAGCACGTGA", 5, 17))))



candidate_spacers$design1_PBS <- tolower(substr(candidate_spacers$design1_pegrnaspacer_revcomp, 4, 16))
candidate_spacers$design3_PBS <- tolower(substr(candidate_spacers$design3_pegrnaspacer_revcomp, 4, 16))
candidate_spacers$design6_PBS <- tolower(substr(candidate_spacers$design6_pegrnaspacer_revcomp, 4, 16))



######### Generate 3N

#make sure no 3 are the same for from the same origial pegRNA (aka mroe potential to cross-talk) within-pegRNAs


#Make all possible 64 combos of 3N

# Define the nucleotides
bases <- c("A", "T", "G", "C")
# Generate all 3-letter combinations
combos <- expand.grid(bases, bases, bases)
# Collapse each combination into a string
triplets <- apply(combos, 1, paste0, collapse = "")

#To make it fair, remove the 5 best scoring and 12 worst scoring 3N from Ext Fig 2E
#https://www.nature.com/articles/s41586-022-04922-8/figures/7
#best bois: "ATT", "AAG", "ACG", "CCC", "ACC"
#bad bois: "TGA", "TAA", "GGA", "TGG", "TGT", "CGA", "TTG", "TCA", "TTA", "GAG", "TTT", "GGT"
remove_from_3NBCs <- c(
  "ATT", "AAG", "ACG", "CCC", "ACC", "TGA", "TAA", "GGA", 
  "TGG", "TGT", "CGA", "TTG", "TCA", "TTA", "GAG", "TTT", "GGT"
)

triplets <- triplets[!(triplets %in% remove_from_3NBCs)]




#Repeat the 64 BC, scramble it so it's diff for each design within-original-spacer, to make it easier to detect cross-talk

candidate_spacers$design1_3nBC <- sample(rep(triplets, length.out = nrow(candidate_spacers)))
candidate_spacers$design3_3nBC <- sample(rep(triplets, length.out = nrow(candidate_spacers)))
candidate_spacers$design6_3nBC <- sample(rep(triplets, length.out = nrow(candidate_spacers)))



#Now, to put it into the the pegRNA sequence, it has to be the revcomp, so the above seq is what goes into the actual edit site
#The 3N edit will be the revcomp of what we put into the pegRNA transcript

dna_set.design1_3nBC <- DNAStringSet(candidate_spacers$design1_3nBC)
dna_set.design1_3nBC.revcomp <- reverseComplement(dna_set.design1_3nBC)
candidate_spacers$design1_3nBC.revcomp <- as.character(dna_set.design1_3nBC.revcomp)


dna_set.design3_3nBC <- DNAStringSet(candidate_spacers$design3_3nBC)
dna_set.design3_3nBC.revcomp <- as.character(reverseComplement(dna_set.design3_3nBC))
candidate_spacers$design3_3nBC.revcomp <- as.character(dna_set.design3_3nBC.revcomp)



dna_set.design6_3nBC <- DNAStringSet(candidate_spacers$design6_3nBC)
dna_set.design6_3nBC.revcomp <- as.character(reverseComplement(dna_set.design6_3nBC))
candidate_spacers$design6_3nBC.revcomp <- as.character(dna_set.design6_3nBC.revcomp)



#check that each row's do not match! 

table(candidate_spacers$design1_3nBC == candidate_spacers$design3_3nBC |
        candidate_spacers$design1_3nBC == candidate_spacers$design6_3nBC |
        candidate_spacers$design3_3nBC == candidate_spacers$design6_3nBC )

########################################################################################################################################################################
##ALERT ALERT, NEED TO CHECK THIS EVERY TIME!!! RERUN IT UNTIL ALL BUT 2 ARE FALSE!###########################################################################################
########################################################################################################################################################################

### Generate pegRNA seq

#Full pegRNA goes [20bp spacer] [scaffold] [RTTf] [KEYrc] [3nBC] [PBSf] [evopreQ1]

#This one is derived from pLannotate + Troy's scaffold #3 - a Liu lab one that only differs from Choi 2022 by 2 bp (3rd from the 3' end)


#Of the 10x pegRNA, it behaved great, making up 10% of the reads
#https://www.biorxiv.org/content/10.1101/2024.09.30.615957v1.full.pdf figure 5
#gttttagagctagaaatagcaagttaaaataaggctagtccgttatcaacttgaaaaagtgggaccgagtcggtcc

#i ALSO included the A:U flip!! gtttAagagctagaaatagcaagttTaaataaggctagtccgttatcaacttgaaaaagtgggaccgagtcggtccT

candidate_spacers$design1_wholepegRNA <- paste0(candidate_spacers$design1_pegrnaspacer, "gtttAagagctagaaatagcaagttTaaataaggctagtccgttatcaacttgaaaaagtgggaccgagtcggtccT", candidate_spacers$design1_RTT, "TCC", candidate_spacers$design1_3nBC.revcomp, candidate_spacers$design1_PBS)
candidate_spacers$design3_wholepegRNA <- paste0(candidate_spacers$design3_pegrnaspacer, "gtttAagagctagaaatagcaagttTaaataaggctagtccgttatcaacttgaaaaagtgggaccgagtcggtccT", candidate_spacers$design3_RTT, "TCC",candidate_spacers$design3_3nBC.revcomp, candidate_spacers$design3_PBS)



#design 6's key is unique to each spacer, so needs a special script moment


dna_set.design6_key <- DNAStringSet(candidate_spacers$design6_key)
revcomp_set.design6_key <- reverseComplement(dna_set.design6_key)
candidate_spacers$design6_key_revcomp <- as.character(revcomp_set.design6_key)


candidate_spacers$design6_wholepegRNA <- paste0(candidate_spacers$design6_pegrnaspacer, "gtttAagagctagaaatagcaagttTaaataaggctagtccgttatcaacttgaaaaagtgggaccgagtcggtccT", candidate_spacers$design6_RTT, candidate_spacers$design6_key_revcomp, candidate_spacers$design6_3nBC.revcomp, candidate_spacers$design6_PBS)


#candidate_spacers$design1_wholepegRNA[1]






############################################################################################################################################################################################################################################################################################################
#### Sanity check on GC content distribution

### What is their GC content? 

candidate_spacers$design6_pegrnaspacer.GCcontent <- (stringr::str_count(candidate_spacers$design6_pegrnaspacer, "[GC]") / nchar(candidate_spacers$design6_pegrnaspacer)) * 100

candidate_spacers$design3_pegrnaspacer.GCcontent <- (stringr::str_count(candidate_spacers$design3_pegrnaspacer, "[GC]") / nchar(candidate_spacers$design3_pegrnaspacer)) * 100

candidate_spacers$design1_pegrnaspacer.GCcontent <- (stringr::str_count(candidate_spacers$design1_pegrnaspacer, "[GC]") / nchar(candidate_spacers$design1_pegrnaspacer)) * 100

summary(candidate_spacers$design6_pegrnaspacer.GCcontent)
summary(candidate_spacers$design3_pegrnaspacer.GCcontent)
summary(candidate_spacers$design1_pegrnaspacer.GCcontent)

table(candidate_spacers$design6_pegrnaspacer.GCcontent > 80)

#It runs a little hot re: GC content! Median is 65, but max is 85. Ideally we don't have any that are <20% or >80%, based on RGEN recommendations.




#################################################################################################################################################################################################################################
#### QC - make sure there are no homopolymer stretches
#Repetitive bases are defined as any of the following: five contiguous adenines, five contiguous cytosines, four contiguous guanines, or four contiguous uracils. 
#according to: https://link.springer.com/article/10.1186/s13059-015-0784-0


#Check homopolymer of new pegRNA spacer - more stringent on Ts bc it's a pegRNA
candidate_spacers$design1_pegrnaspacer_homopolymer <- grepl("(A{5}|C{5}|G{5}|T{4})", candidate_spacers$design1_pegrnaspacer)
candidate_spacers$design3_pegrnaspacer_homopolymer <- grepl("(A{5}|C{5}|G{5}|T{4})", candidate_spacers$design3_pegrnaspacer)
candidate_spacers$design6_pegrnaspacer_homopolymer <- grepl("(A{5}|C{5}|G{5}|T{4})", candidate_spacers$design6_pegrnaspacer)


table(candidate_spacers$design6_3mTAPE_homopolymer)
subset(candidate_spacers, design6_pegrnaspacer_homopolymer == TRUE |design1_pegrnaspacer_homopolymer == TRUE |design3_pegrnaspacer_homopolymer == TRUE )[,c("Name.ID","design1_pegrnaspacer","design3_pegrnaspacer","design6_pegrnaspacer")]

#Molly's call: These pegRNAs are fine, let's just test them!!

#Check homopolymer of 4mTAPE

candidate_spacers$design1_3mTAPE_homopolymer <- grepl("(A{5}|C{5}|G{5}|T{5})", candidate_spacers$design1_3mTAPE)
candidate_spacers$design3_3mTAPE_homopolymer <- grepl("(A{5}|C{5}|G{5}|T{5})", candidate_spacers$design3_3mTAPE)
candidate_spacers$design6_3mTAPE_homopolymer <- grepl("(A{5}|C{5}|G{5}|T{5})", candidate_spacers$design6_3mTAPE)


subset(candidate_spacers, (design1_3mTAPE_homopolymer == TRUE |design1_3mTAPE_homopolymer == TRUE |design1_3mTAPE_homopolymer == TRUE ))[,c("Name.ID","design1_3mTAPE","design3_3mTAPE","design6_3mTAPE")]

#Molly's call: These few 3mTAPEs are effed! cut them

candidate_spacers.homopolymerremoved <- subset(candidate_spacers, !(design1_3mTAPE_homopolymer == TRUE |design1_3mTAPE_homopolymer == TRUE |design1_3mTAPE_homopolymer == TRUE ))

length(unique(candidate_spacers.homopolymerremoved$Name.ID))

#With these filtered out, there are now 471 in our library

#################################################################################################################################################################################################################################
#### ON TARGET
#Rate the new, monomer spacers via crisprScore!!!

#It's easiest to just do the CRISPRater algorithm, Labuhn et al. 2018


candidate_spacers.homopolymerremoved$design1_pegrnaspacer.ontarget <- getCRISPRaterScores(candidate_spacers.homopolymerremoved$design1_pegrnaspacer)
candidate_spacers.homopolymerremoved$design3_pegrnaspacer.ontarget <- getCRISPRaterScores(candidate_spacers.homopolymerremoved$design3_pegrnaspacer)
candidate_spacers.homopolymerremoved$design6_pegrnaspacer.ontarget <- getCRISPRaterScores(candidate_spacers.homopolymerremoved$design6_pegrnaspacer)

summary(candidate_spacers.homopolymerremoved$design1_pegrnaspacer.ontarget)
summary(candidate_spacers.homopolymerremoved$design3_pegrnaspacer.ontarget)
summary(candidate_spacers.homopolymerremoved$design6_pegrnaspacer.ontarget)

#Worst is 0.47,... median is 0.66ish... i think we're probably good!!


###########################################################################
#### oPool for new designs -  Add common structure to the pegRNAs and 4mTAPEs!


#[RE arms for oPool cloning-hU64bpoverhang]-pegRNAspacer-scaffold-rtt-KEY3NBC-pbs-evopreq1-7xT-TAPE10NBC-4mTAPE[4-bpRE arms for oPool cloning]


#[RE arms for oPool cloning-hU64bpoverhang] "ACTCGAGCCACCTGCTCTC4bpL" | source: PAQCI RN, modified from left side from GGA inter3tape deletion assay, build team
#candidate_spacers.homopolymerremoved$pegRNA | source: from df
#evopreq1 "TTGACGCGGTTCTATCTAGTTACGCGTTAAACCAACTAGAAA" | source: from Choi 2022 PL176
#7xT "TTTTTTT" | source: duh
#candidate_spacers.homopolymerremoved$TAPE10NBC | source: from df
#candidate_spacers.homopolymerremoved$3mTAPE| source: from df
#[4-bpRE arms for oPool cloning] "4bpRGAGAGCAGGTGGGCCGGCC" | source: PAQCI RNright side from GGA inter3tape deletion assay, build team


#Design 1

candidate_spacers.homopolymerremoved$design1_oligo <- paste0("ACTCGAGCCACCTGCTCTC4bpL",  #left sidecloning, paqci
       candidate_spacers.homopolymerremoved$design1_wholepegRNA, #pegRNA
       "TTGACGCGGTTCTATCTAGTTACGCGTTAAACCAACTAGAAA",  #evopreq1
       "TTTTTTT" ,
       "tapebarcod",
       candidate_spacers.homopolymerremoved$design1_3mTAPE,
       "4bpRGAGAGCAGGTGGGCCGGCC" #right sidecloning, paqci
       )

table(nchar(
  candidate_spacers.homopolymerremoved$design1_oligo))

#Design 1 : 293 bp long



#Design 3
candidate_spacers.homopolymerremoved$design3_oligo <- paste0("ACTCGAGCCACCTGCTCTC4bpL",  #left sidecloning, paqci
                                                             candidate_spacers.homopolymerremoved$design3_wholepegRNA, #pegRNA
                                                             "TTGACGCGGTTCTATCTAGTTACGCGTTAAACCAACTAGAAA",  #evopreq1
                                                             "TTTTTTT" ,
                                                             "tapebarcod",
                                                             candidate_spacers.homopolymerremoved$design3_3mTAPE,
                                                             "4bpRGAGAGCAGGTGGGCCGGCC") #right sidecloning, paqci

table(nchar(
  candidate_spacers.homopolymerremoved$design3_oligo))

#Design 3 : 293 bp long


#Design 6

candidate_spacers.homopolymerremoved$design6_oligo <- paste0("ACTCGAGCCACCTGCTCTC4bpL",  #left sidecloning, paqci
                                                             candidate_spacers.homopolymerremoved$design6_wholepegRNA, #pegRNA
                                                             "TTGACGCGGTTCTATCTAGTTACGCGTTAAACCAACTAGAAA",  #evopreq1
                                                             "TTTTTTT" ,
                                                             "tapebarcod",
                                                             candidate_spacers.homopolymerremoved$design6_3mTAPE,
                                                             "4bpRGAGAGCAGGTGGGCCGGCC") #right sidecloning, paqci

table(nchar(
  candidate_spacers.homopolymerremoved$design6_oligo))

#Design 6 : 291 bp long!
#why is it only 290?

#TODO - ANNOTATE AND SANITY CHECK THESE IN BENCHLING!!!! do it as the first example of auto-annotate!



#Where do we seq from? Where do we amp from for sequencing? Flanking the 
#i was thinking we could stick a new primer in the U6 and then stick a primer in the backbone
# by my estimate, primary amplicon size ~250bp if we are amplifying immediate flanks of  "epegRNA-KEY3N-7xT-10N-3mTAPE"




######################################################################################################################################################
#### Now, pivot longer so that each pegRNA/TAPE has its own row!!


design1 <- candidate_spacers.homopolymerremoved[,c("Name.ID", "design1_key", "design1_pegrnaspacer", "design1_3mTAPE", "design1_RTT", "design1_PBS", "design1_3nBC","design1_wholepegRNA", "design1_oligo")]
colnames(design1) <-c("Name.ID",  "key","pegrnaspacer", "3mTAPE", "RTT", "PBS","3nBC", "wholepegRNA", "oligo")
design1$design <- "design1"
design1$RealID <- paste0(design1$Name.ID, "-", design1$design)

design3 <- candidate_spacers.homopolymerremoved[,c("Name.ID", "design3_key", "design3_pegrnaspacer", "design3_3mTAPE", "design3_RTT", "design3_PBS","design3_3nBC", "design3_wholepegRNA", "design3_oligo")]
colnames(design3) <-c("Name.ID", "key", "pegrnaspacer", "3mTAPE", "RTT", "PBS", "3nBC","wholepegRNA", "oligo")
design3$design <- "design3"
design3$RealID <- paste0(design3$Name.ID, "-", design3$design)


design6 <- candidate_spacers.homopolymerremoved[,c("Name.ID",  "design6_key", "design6_pegrnaspacer", "design6_3mTAPE", "design6_RTT", "design6_PBS","design6_3nBC", "design6_wholepegRNA", "design6_oligo")]
colnames(design6) <-c("Name.ID", "key", "pegrnaspacer", "3mTAPE", "RTT", "PBS", "3nBC", "wholepegRNA", "oligo")
design6$design <- "design6"
design6$RealID <- paste0(design6$Name.ID, "-", design6$design)


orthoTAPEs.unfiltered <- rbind(design1, design3, design6)

dim(orthoTAPEs.unfiltered)
#woo hoo!!!!!! 1875 currently. this will make it much easier to filter!




#################################################################################################################################################################################################################################
#### OFF TARGETS

# Can we cut off any that are as bad as the beloved TAPE HEK3 pegRNA?
# Score anything using CRISPRoff
# Need to do it at this tage, so that we can cut the library downm and pull the appropriate nTCs etc
# Genuinely don't need to worry about offtargets for the rest - they are predetermind from EFD3, from Haedong etc, etc


# CRISPRoff was run on the UI, I had to put it in 100 batches at a time
# I used the script "OneDrive - Allen Institute/SEAHUB/Analysis_Data/DesignLibs/20250422_newmonomers/20250521_crisproff/20250521_collating_offt_results.R" modified from Flo to bring them into R and collate them
#

#We should've submitted 2567, but we are only getting 2387 back
#looks like we lost 180. We will see what these are:

crisproff <- read.csv("OneDrive - Allen Institute/SEAHUB/Analysis_Data/DesignLibs/20250422_newmonomers/20250521_crisproff/20250521_gRNA_summary.csv")


length(crisproff$gRNA_sequence)
length(unique(crisproff$gRNA_sequence))
#looks like 11 are duplicated

#don't need this first column, so can just subset and make unique, removing the 100 dups!

crisproff <- unique(crisproff[,-1])

crisproff$spacer <- substr(crisproff$gRNA_sequence, 1, nchar(crisproff$gRNA_sequence) - 3)

#How many are in both?

table(orthoTAPEs.unfiltered$pegrnaspacer %in% crisproff$spacer)

# FALSE  TRUE 
# 34  1841

table(crisproff$spacer %in% orthoTAPEs.unfiltered$pegrnaspacer )
# FALSE  TRUE 
# 446  1941 


#TODO FOLLOW UP ON THE FAILED 34 LATER! WHICH ARE THEY? SO BAD CRISPROFF CANT HANDLE IT?
#subset(orthoTAPEs, !(pegrnaspacer %in% crisproff$spacer)

#Subset to the ones that are going to be in the library

orthotapes.crisproff <- subset(orthoTAPEs.unfiltered, pegrnaspacer %in% crisproff$spacer | pegrnaspacer == "GGATGATGGTGAGCACGTGA")


# I am assuming all of the above are postiive controls etc, and not new orthotape designs
crisproff[!(crisproff$spacer %in% orthoTAPEs.unfiltered$pegrnaspacer), "type"] <- "efd3_haedong_NTC"

table(crisproff$type)

# ChoiHEK3perfect             newspacer efd3_haedong_NTC 
# 1                  1940                   446 

#Let's confirm that the remaining 446 are not in the orthoTAPE library
dim(subset(crisproff, type == "efd3_haedong_NTC" & spacer %in% orthoTAPEs.unfiltered$pegrnaspacer))
#(Confirmed!)


#Okay, now let's merge them together

crisproff.merged <- left_join(crisproff, orthotapes.crisproff, by = c("spacer"="pegrnaspacer"))


table(crisproff.merged$type, crisproff.merged$design)
#                           design1 design3 design6
# ChoiHEK3perfect             1       0       0
# newspacer                 615     613     713
# efd3_haedong_NTC       0       0       0


crisproff.merged[is.na(crisproff.merged$design), "design"] <- "efd3_haedong_NTC"

table(crisproff.merged$type, is.na(crisproff.merged$design))
#                         FALSE TRUE
# ChoiHEK3perfect           1    0
# newspacer              1941    0
# efd3_haedong_NTC     0  446

#Looking good, bc the not-new-tapedesigns are not in orthoTAPE!


crisproff.merged[is.na(crisproff.merged$design), "design"] <- "efd3_haedong_NTC"
#                   FALSE
# ChoiHEK3perfect      1
# efd3_haedong_NTC   446
# newspacer         1941


#Which of these are NTCs?


fororthobrunello.seta <- read.xlsx("OneDrive - Allen Institute/SEAHUB/Analysis_Data/DesignLibs/20250422_newmonomers/seta_brunello_sansondoench2018.xlsx")
fororthobrunello.seta$set <- "A"
fororthobrunello.setb <- read.xlsx("OneDrive - Allen Institute/SEAHUB/Analysis_Data/DesignLibs/20250422_newmonomers/seta_brunello_sansondoench2018.xlsx")
fororthobrunello.setb$set <- "B"
fororthobrunello <- rbind(fororthobrunello.seta, fororthobrunello.setb)

fororthobrunello.ntc <- subset(fororthobrunello, Annotated.Gene.Symbol == 'CONTROL')
fororthobrunello.ntc$sgRNA.Sequence <- sub("^.", "G", fororthobrunello.ntc$sgRNA.Sequence)

crisproff.merged[crisproff.merged$spacer %in% fororthobrunello.ntc$sgRNA.Sequence, "type"] <- "NTC"


table(crisproff.merged$design)
table(crisproff.merged$type)
table(crisproff.merged$type, crisproff.merged$design)


#Now - let's plot it!

choi_CRITICAL <- subset(crisproff.merged, spacer == "GGATGATGGTGAGCACGTGA")$CRITICAL

ggplot(crisproff.merged, aes(x = CRITICAL, fill = type)) +
  geom_histogram(bins = 100) +
  geom_vline(xintercept = choi_CRITICAL, color = "#FF8C00", size = 0.8, linetype = "dashed")+
  scale_fill_manual(values = c("newspacer" = "#B2182B", "efd3_haedong_NTC" = "#2b8cbe", "ChoiHEK3perfect" = "#FF8C00", "NTC"="#D3D3D3")) +
  theme_minimal() +
   labs(
    title = "Number of CRISPROff's CRITICAL Off-target predictions",
    x = "Number of CRITICAL off targets",
    y = "Number of spacers with this Number of CRITICALs",
  )+
  facet_wrap(~ design) +  # replace with your column name
  scale_x_log10()




choi_MAJOR <- subset(crisproff.merged, spacer == "GGATGATGGTGAGCACGTGA")$MAJOR

ggplot(crisproff.merged, aes(x = MAJOR, fill = type)) +
  geom_histogram(bins = 100) +
  geom_vline(xintercept = choi_MAJOR, color = "#FF8C00", size = 0.8, linetype = "dashed")+
  scale_fill_manual(values = c("newspacer" = "#B2182B", "efd3_haedong_NTC" = "#2b8cbe", "ChoiHEK3perfect" = "#FF8C00", "NTC"="#D3D3D3")) +
  theme_minimal() +
  labs(
    title = "Off-target predictions for MAJOR",
    x = "Number of MAJOR off targets",
    y = "Number of spacers with this Number of MAJOR",
  )+
  facet_wrap(~ design) +  # replace with your column name
  scale_x_log10()




choi_MODERATE <- subset(crisproff.merged, spacer == "GGATGATGGTGAGCACGTGA")$MODERATE

ggplot(crisproff.merged, aes(x = MODERATE, fill = type)) +
  geom_histogram(bins = 100) +
  geom_vline(xintercept = choi_MODERATE, color = "#FF8C00", size = 0.8, linetype = "dashed")+
  scale_fill_manual(values = c("newspacer" = "#B2182B", "efd3_haedong_NTC" = "#2b8cbe", "ChoiHEK3perfect" = "#FF8C00", "NTC"="#D3D3D3")) +
  theme_minimal() +
  labs(
    title = "Off-target predictions for MODERATE",
    x = "Number of MODERATE off targets",
    y = "Number of spacers with this Number of MODERATE",
  )+
  facet_wrap(~ design) +  # replace with your column name
  scale_x_log10()


#How many remain of each kind if we cut off all that are worse than Choi's?

choi_CRITICAL
table(crisproff.merged$CRITICAL > choi_CRITICAL, crisproff.merged$design)

#We would keep:  395 +  372   +  366 : 1133

crisproff.filtered <- subset(crisproff.merged, CRITICAL < choi_CRITICAL | CRITICAL == choi_CRITICAL)

table(crisproff.filtered$design)
length(unique(crisproff.filtered$gRNA_sequence))

orthoTAPEs <- subset(orthoTAPEs.unfiltered, pegrnaspacer %in% crisproff.filtered$spacer)

table(orthoTAPEs$design)

# design1 design3 design6 
# 395     372     366 


orthoTAPEs$origin <- "elsewhere"
orthoTAPEs[grepl("Synth", orthoTAPEs$Name.ID), "origin"] <- "EmilyNewSynth"
orthoTAPEs[grepl("Deep", orthoTAPEs$Name.ID), "origin"] <- "DeepPrime"

table(orthoTAPEs$design,orthoTAPEs$origin )



#################################################################################################################################################################################################################################
# ADD IN EMILY'S HEK3 PLAYGROUND!!!!

#this is varying 8 diff lengths of RTT and Spacer for the original HEK3

hek3playground <- read.xlsx("OneDrive - Allen Institute/SEAHUB/Analysis_Data/DesignLibs/20250422_newmonomers/20250507_emily_hek3playground.xlsx")


#Let's do all by all!

hek3playground.allbyall <- merge(hek3playground[,c("Length", "RTT")], hek3playground[,c("Length", "PBS")], by = NULL, suffixes = c("RTT", "PBS"))


#Give them IDs, that track the length of the rtt/pbs!

hek3playground.allbyall$ID <- paste0("RTT", hek3playground.allbyall$LengthRTT, "_PBS", hek3playground.allbyall$LengthPBS, "-HEK3playground")

#Make pegRNAs, memily-style

#Give them diff 3N barcodes

#Repeat the 64 BC, scramble it so it's diff for each design within-original-spacer, to make it easier to detect cross-talk

hek3playground.allbyall$BC3N <- sample(rep(triplets, length.out = nrow(hek3playground.allbyall)))

#revcomp the BC3N, bc it needs to be in the revcomp orientation to go into the pegRNA transcript

dna_set.BC3N <- DNAStringSet(hek3playground.allbyall$BC3N)
dna_set.BC3N.revcomp <- as.character(reverseComplement(dna_set.BC3N))
hek3playground.allbyall$BC3N.revcomp <- as.character(dna_set.BC3N.revcomp)



hek3playground.allbyall$wholepegrna <- paste0("GGATGATGGTGAGCACGTGAgtttAagagctagaaatagcaagttTaaataaggctagtccgttatcaacttgaaaaagtgggaccgagtcggtccT", hek3playground.allbyall$RTT, "TCC", hek3playground.allbyall$BC3N.revcomp, hek3playground.allbyall$PBS)


#Make it an oligo, with original 3mTAPE


hek3playground.allbyall$oligo <- paste0("ACTCGAGCCACCTGCTCTC4bpL",  #left sidecloning, paqci
                                                hek3playground.allbyall$wholepegrna, #pegRNA
                                                             "TTGACGCGGTTCTATCTAGTTACGCGTTAAACCAACTAGAAA",  #evopreq1
                                                             "TTTTTTT" ,
                                                             "tapebarcod",
                                                "GGATGATGGTGAGCACGTGATGGTGAGCACGTGATGGTGAGCACGTGATGGTGAGCACG", #hek3_1_3mTAPE, as from the Design-1 oligo pool above
                                                             "4bpRGAGAGCAGGTGGGCCGGCC") #right sidecloning, paqci
#Annotate the df

hek3playground.allbyall$pegrnaspacer <- "GGATGATGGTGAGCACGTGA"
hek3playground.allbyall$ThreemTAPE <- "GGATGATGGTGAGCACGTGATGGTGAGCACGTGATGGTGAGCACGTGATGGTGAGCACG"
hek3playground.allbyall$design <- "hek3playground"
hek3playground.allbyall$Name.ID <- "original_hek3tape1"
hek3playground.allbyall$key <- "GGA"

hek3playground.allbyall <- hek3playground.allbyall[,c("Name.ID", "key", "pegrnaspacer", "ThreemTAPE", "RTT", "PBS", "BC3N", "wholepegrna", "oligo","design", "ID")]

colnames(hek3playground.allbyall) <- c("Name.ID",  "key", "pegrnaspacer", "3mTAPE",  "RTT",    "PBS",   "3nBC",  "wholepegRNA", "oligo",   "design" , "RealID")


orthoTAPEs_and_hek3play <- rbind(orthoTAPEs ,hek3playground.allbyall )



#########################################################################################################################################################################################################
#########################################################################################################################################################################################################
#########################################################################################################################################################################################################
#put in controls/ntc/etc
#### Add "positive" controls etc by hand!!

# 2 Types: Choi's, Haedong's 2
# x 3 styles: original (2N!), memily's, and then PAM diverse in the 3mTAPE (paired with memily-style)


### Choi's original 48 from EDF3
# 3×TAPE region was accompanied by a pegRNA-expressing cassette designed to target it with a 4- to 6-bp insertion
# (16 possible 2-bp barcodes followed by a 2- to 4-bp key sequence).
#a pool of 48 pegRNA-by-3×TAPE constructs and collected cells after 4 days

# Also add choi's 48 original with HIS original backbones!!!!!! this means not troy's backbone and not the A:U FLIP!!! unsure if it's evopreq1?
# I believe this is choi's, need to confirm it: GTTTTAGAGCTAGAAATAGCAAGTTAAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGTGGGACCGAGTCGGTCC


#Read in Choi's oligo, it has both 2NpegRNA and 3mTAPE in it
#Benchling annotation of Choi's pegRNA: https://seahub.benchling.com/s/seq-uzlatSl80coRcJW4UZJG?m=slm-ObyXhUz3rqzRCVnz5tGp

#Split it based on gRNA scaffold "GTTTTAGAGCTAGAAATAGCAAGTTAAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGTGGCACCGAGTCGGTGC",
#the 6xTs
#the 2N



#i checked it against by-hand, against an epegRNA we used a lot PL251:
# 
# 
# 
# GGATGATGGTGAGCACGTGA #DTT-spacer-from-pl251
# GTTTTAGAGCTAGAAATAGCAAGTTAAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGTGGCACCGAGTCGGTGCT #pl251 scaffold
# CACCATCA TCCTGT CGTGCTCACCATC #RTT key insert PBS from pl251 
# 
# GGATGATGGTGAGCACGTGA #2Npeg-3xTAPE-1 suptab4 spacer by hand
# GTTTTAGAGCTAGAAATAGCAAGTTAAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGTGGCACCGAGTCGGTGCT #sup tab4 scaffold  by hand
# CACCATCA TCCNN CGTGCTCACCATC #2Npeg-3xTAPE-1 suptab4 RTT key insert PBS  by hand
# GGATGATGGTGAGCACGTGATGGTGAGCACGTGATGGTGAGCACGTGATGGTGAGC ##2Npeg-3xTAPE-1 suptab4  1x3mTAPE  by hand
#
#
# GGATGATGGTGAGCACGTGA #molly's script  spacer
# GTTTTAGAGCTAGAAATAGCAAGTTAAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGTGGCACCGAGTCGGTGC #molly's script spacer scaffold
# T CACCATCA TCC #molly's script  spacer RTT key . this is bc choi did NOT use the T, so it gets put into the RTT for the ones that DO hvae the T!
# CGTGCTCACCATC # molly script PBS
# GGATGATGGTGAGCACGTGATGGTGAGCACGTGATGGTGAGCACGTGATGGTGAGC #molly script 1x3mTAPE
# 
# We are all set!


efd3 <- read.xlsx("OneDrive - Allen Institute/SEAHUB/Analysis_Data/DesignLibs/20250422_newmonomers/2022choi_suptable4_EFD3_2npegRNA3mTAPE.xlsx")

efd3$oligo_original <- efd3$oligo

efd3 <- efd3 %>%
  separate(oligo, into = c("pegRNA", "threemTAPE"), sep = "TTTTTT") #these are accurate!


efd3$pegRNA_original <- efd3$pegRNA

table(nchar(efd3$pegRNA_original))
efd3$pegRNA_original_length <- nchar(efd3$pegRNA_original)


efd3 <- efd3 %>%
  separate(pegRNA, into = c("protospacer", "RTTcargoPBS"), sep = "GTTTTAGAGCTAGAAATAGCAAGTTAAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGTGGCACCGAGTCGGTGC") %>%
  separate(RTTcargoPBS, into = c("RTTKEY", "PBS"), sep = "NN")
  
#there is a problem here - a lot of these scaffolds dont use the last "T" at the end!! even tho the T is needed. standard is gttttagagctagaaatagcaagttaaaataaggctagtccgttatcaacttgaaaaagtggcaccgagtcggtgcT
#but we will proceed with gttttagagctagaaatagcaagttaaaataaggctagtccgttatcaacttgaaaaagtggcaccgagtcggtgc (no T) since that's what choi used
#we will proceed, appending the T to the end of the

#Now, replace the 2N with 2N drawn randomly!

efd3$originaldesigns_newoligostructure <- paste0("ACTCGAGCCACCTGCTCTC4bpL",  #left sidecloning, paqci
                                                 efd3$pegRNA_original, #pegRNA, no evopreq1! that will be memily style
                                                             "TTTTTTT" ,
                                                             "tapebarcod",
                                                             efd3$threemTAPE,
                                                             "4bpRGAGAGCAGGTGGGCCGGCC") #right sidecloning, paqci



#Now, replace the 2N with NN drawn randomly from the list of 16 permutations of AGTC draw 2 with replacement

permutations <- tolower(c(
  "AA", "AG", "AT", "AC",
  "GA", "GG", "GT", "GC",
  "TA", "TG", "TT", "TC",
  "CA", "CG", "CT", "CC"
))

# Repeat each permutation 3 times to make 48 total
perm48 <- sample(rep(permutations, each = 3))

# Rplace the 48 with with NN replaced

efd3$originaldesigns_newoligostructureBARCODED <- mapply(function(seq, perm) sub("NN", perm, seq), efd3$originaldesigns_newoligostructure, perm48)

#WRITE OUT THE 2N INTO A NEW COLUMN, BUT REVCOMP IT

#revcomp the BC3N, bc it needs to be in the revcomp orientation to go into the pegRNA transcript

dna_set.perm48 <- DNAStringSet(perm48)
dna_set.perm48.revcomp <- reverseComplement(dna_set.perm48)
efd3$barcode2n <- as.character(dna_set.perm48.revcomp)


### Format Haedong's two, unchanged, into our opool format! add in Haedong's two new, with custom 3N by hand
#dnmt1_1 3mTAPE GGAA ACAGGGGCCAGAA ACAGGGGCCAGAA ACAGGGGCCAGAA ACAGGGGCCAGAA TA.  pegRNA must be: DNMT1 GGAAACAGGGGCCAGAAACA
#rnf2_9 3mTAPE GGAC CTGAGGGTCTTAC CTGAGGGTCTTAC CTGAGGGTCTTAC CTGAGGGTCTTAC AA.  pegRNA must be: RNF2 GGACCTGAGGGTCTTACCTG

#haedong pegRNA DMNT1 - GGAAACAGGGGCCAGAAACAGTTTTAGAGCTAGAAATAGCAAGTTAAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGTGGCACCGAGTCGGTGCTTCTGGCCCCTGTTTCCNNNTTCTGGCCCCTGTTTTGACGCGGTTCTATCTAGTTACGCGTTAAACCAACTAGAAA
#haedong pegRNA RNF2 - GGACCTGAGGGTCTTACCTGGTTTTAGAGCTAGAAATAGCAAGTTAAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGTGGCACCGAGTCGGTGCGTAAGACCCTCAGGTCCNNNGTAAGACCCTCAGGTTTGACGCGGTTCTATCTAGTTACGCGTTAAACCAACTAGAAA


haedong2 <- data.frame("ID" = c("Haedong_dnmt1_1", "Haedong_rnf2_9"))

haedong2$pegrnaspacer <- c("GGAAACAGGGGCCAGAAACA", "GGACCTGAGGGTCTTACCTG")


haedong2$oligos <- c(paste0("ACTCGAGCCACCTGCTCTC4bpL",  #left sidecloning, paqci
                                                 "GGAAACAGGGGCCAGAAACAGTTTTAGAGCTAGAAATAGCAAGTTAAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGTGGCACCGAGTCGGTGCTTCTGGCCCCTGTTTCCatgTTCTGGCCCCTGTTTTGACGCGGTTCTATCTAGTTACGCGTTAAACCAACTAGAAA", #DNMT1 pegRNA
                                                 "TTTTTTT" ,
                                                 "tapebarcod",
                                                 "GGAAACAGGGGCCAGAAACAGGGGCCAGAAACAGGGGCCAGAAACAGGGGCCAGAATA", #dmnt1 threeMtape
                                                 "4bpRGAGAGCAGGTGGGCCGGCC") #right sidecloning, paqci
                                        ,
                                        paste0("ACTCGAGCCACCTGCTCTC4bpL",  #left sidecloning, paqci
                                               "GGACCTGAGGGTCTTACCTGGTTTTAGAGCTAGAAATAGCAAGTTAAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGTGGCACCGAGTCGGTGCGTAAGACCCTCAGGTCCgtaGTAAGACCCTCAGGTTTGACGCGGTTCTATCTAGTTACGCGTTAAACCAACTAGAAA", #RNF2 pegRNA
                                               "TTTTTTT" ,
                                               "tapebarcod",
                                               "GGACCTGAGGGTCTTACCTGAGGGTCTTACCTGAGGGTCTTACCTGAGGGTCTTACAA", #rnf2 threeMtape
                                               "4bpRGAGAGCAGGTGGGCCGGCC")
)

haedong2$barcode2n.orig <- c("cat", "tac") #recomp of whats in the above



### Put the 48 together like MEMILY style, with evopreq1 and the full a:u flip scaffold, and a new 3N barcode

#thenInclude 2N (Programmed) and then also 3N with Liu lab A:U flip scaffold and evopreq
#So it's ~ duplicated, but with a 3N BC like rest of the library vs 2N like our library




efd3$barcode3n <- sample(rep(triplets, length.out = nrow(efd3)))


dna_set.efd3barcode3n <- DNAStringSet(efd3$barcode3n )
dna_set.efd3barcode3n.revcomp <- reverseComplement(dna_set.efd3barcode3n)
efd3$barcode3n.revcomp <- as.character(dna_set.efd3barcode3n.revcomp)


efd3$originaldesigns_fullMemily <- paste0("ACTCGAGCCACCTGCTCTC4bpL",  #left sidecloning, paqci
                                                             efd3$protospacer, #spacers
                                                            "gtttAagagctagaaatagcaagttTaaataaggctagtccgttatcaacttgaaaaagtgggaccgagtcggtccT", #a:u flip scaffold with extra T
                                                      efd3$RTTKEY,
                                          efd3$barcode3n.revcomp,
                                          efd3$PBS,
                                                             "TTGACGCGGTTCTATCTAGTTACGCGTTAAACCAACTAGAAA",  #evopreq1
                                                             "TTTTTTT" ,
                                                             "tapebarcod",
                                          efd3$threemTAPE, #To note! These were too complicated to redesign to match our 4copy 3mTAPEs, so we will leave them as is the original
                                                             "4bpRGAGAGCAGGTGGGCCGGCC") #right sidecloning, paqci



### Do it for Haedong's too! 3N

haedong2$oligos_fullmemily <-  c(paste0("ACTCGAGCCACCTGCTCTC4bpL",  #left sidecloning, paqci
                                        "GGAAACAGGGGCCAGAAACA", #dnmt1 spacer
                                        "gtttAagagctagaaatagcaagttTaaataaggctagtccgttatcaacttgaaaaagtgggaccgagtcggtccT", #a:u flip scaffold with extra T
                                        "TCTGGCCCCTGTTTCCaaaTTCTGGCCCCTGTTTTGACGCGGTTCTATCTAGTTACGCGTTAAACCAACTAGAAA", #rtt key new 3n bc pbs aaa
                                        "TTTTTTT" ,
                                        "tapebarcod",
                                        "GGAAACAGGGGCCAGAAACAGGGGCCAGAAACAGGGGCCAGAAACAGGGGCCAGAATA", #dmnt1 threeMtape
                                        "4bpRGAGAGCAGGTGGGCCGGCC") #right sidecloning, paqci
                                 ,
                                 paste0("ACTCGAGCCACCTGCTCTC4bpL",  #left sidecloning, paqci
                                        "GGACCTGAGGGTCTTACCTG", #rnf2spacer
                                        "gtttAagagctagaaatagcaagttTaaataaggctagtccgttatcaacttgaaaaagtgggaccgagtcggtccT", #a:u flip scaffold with extra T
                                        "AAGACCCTCAGGTCCgggGTAAGACCCTCAGGTTTGACGCGGTTCTATCTAGTTACGCGTTAAACCAACTAGAAA", #cargo ggg
                                        "TTTTTTT" ,
                                        "tapebarcod",
                                        "GGACCTGAGGGTCTTACCTGAGGGTCTTACCTGAGGGTCTTACCTGAGGGTCTTACAA", #rnf2 threeMtape
                                        "4bpRGAGAGCAGGTGGGCCGGCC")
)



haedong2$barcode2n.memily <- c("ttt", "ccc")



#### Now pair Choi's 48 pegRNAs with 3mTAPE that is PAM diverse


efd3.pamdiv <- efd3

efd3.pamdiv$Choi.Name <- paste0("TAPE-", str_split_fixed(efd3.pamdiv$ID, "-", 3)[,3])


#Emily individually made these monomers. read them in, with their keys! fix the NGG, then pair them together to make "3mTAPE"


extractedEFD3monomers <- read.xlsx("OneDrive - Allen Institute/SEAHUB/Analysis_Data/DesignLibs/20250422_newmonomers/20250508_emily_choiEFD3monomers_Extract.xlsx")

extractedEFD3monomers$NGGcountinmonomer <- str_count(extractedEFD3monomers$Monomer.Sequence, "GG")
table(extractedEFD3monomers$NGGcountinmonomer)

subset(extractedEFD3monomers, NGGcountinmonomer > 1)


#I made the 4 variants
#then, paste them together, with the key, to be the new 3mMONOMERS (actuall 4, but the last one is dead)


extractedEFD3monomers$pamdiverse_3mTAPE <- paste0(extractedEFD3monomers$Key, extractedEFD3monomers$Monomer.Sequence, extractedEFD3monomers$NGG1, extractedEFD3monomers$NGG2, extractedEFD3monomers$NGG3)

#now combine with the memily pegrna from efd3 with choi name


efd3.pamdiv.oligos <- merge(efd3.pamdiv[,c("Choi.Name", "protospacer", "RTTKEY", "PBS","barcode3n" )], extractedEFD3monomers[,c("Choi.Name", "pamdiverse_3mTAPE")], by = "Choi.Name", all.x=TRUE)



#Add the barcodes, but shift down by one so they don't match!

z <- 1

efd3.pamdiv.oligos <- efd3.pamdiv.oligos %>%
  mutate(barcode3n.NGG = c(tail(barcode3n, z), head(barcode3n, -z)))

#Now, bc of the lag, need to manually add in the barcodes
efd3.pamdiv.oligos[efd3.pamdiv.oligos$Choi.Name == "TAPE-1", "barcode3n.NGG"] <- "CAG"


#Now make an oligo out of it with memily style scaffold etc



efd3.pamdiv.oligos$PAMdiv_NGGfullMemily <- paste0("ACTCGAGCCACCTGCTCTC4bpL",  #left sidecloning, paqci
                                                  efd3.pamdiv.oligos$protospacer, #spacers
                                          "gtttAagagctagaaatagcaagttTaaataaggctagtccgttatcaacttgaaaaagtgggaccgagtcggtccT", #a:u flip scaffold with extra T
                                          efd3.pamdiv.oligos$RTTKEY,
                                          efd3.pamdiv.oligos$barcode3n.NGG,
                                          efd3.pamdiv.oligos$PBS,
                                          "TTGACGCGGTTCTATCTAGTTACGCGTTAAACCAACTAGAAA",  #evopreq1
                                          "TTTTTTT" ,
                                          "tapebarcod",
                                          efd3.pamdiv.oligos$pamdiverse_3mTAPE, #To note! These were too complicated to redesign to match our 4copy 3mTAPEs, so we will leave them as is the original
                                          "4bpRGAGAGCAGGTGGGCCGGCC") #right sidecloning, paqci


#Give them an ID
efd3.pamdiv.oligos$ID <- paste0(efd3.pamdiv.oligos$Choi.Name, "_PAMdiv3mTAPE")

#NOW DO SAME FOR HAEDONG'S

haedong2.pamdiv <- haedong2

#Diersify PAM
#dnmt1_1 3mTAPE GGAA ACAGGGGCCAGAA ACAaGGGCCAGAA ACAtGGGCCAGAA ACAcGGGCCAGAA TA
#rnf2_9 3mTAPE GGAC CTGAGGGTCTTAC CTGcGGGTCTTAC CTGgGGGTCTTAC CTGtGGGTCTTAC AA

#haedong pegRNA DMNT1 - GGAAACAGGGGCCAGAAACAGTTTTAGAGCTAGAAATAGCAAGTTAAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGTGGCACCGAGTCGGTGCTTCTGGCCCCTGTTTCCNNNTTCTGGCCCCTGTTTTGACGCGGTTCTATCTAGTTACGCGTTAAACCAACTAGAAA
#haedong pegRNA RNF2 - GGACCTGAGGGTCTTACCTGGTTTTAGAGCTAGAAATAGCAAGTTAAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGTGGCACCGAGTCGGTGCGTAAGACCCTCAGGTCCNNNGTAAGACCCTCAGGTTTGACGCGGTTCTATCTAGTTACGCGTTAAACCAACTAGAAA


haedong2.pamdiv <- data.frame("ID" = c("Haedong_dnmt1_1_PAMdivNGG", "Haedong_rnf2_9_PAMdivNGG"))

haedong2.pamdiv$pegrnaspacer <- c("GGAAACAGGGGCCAGAAACA", "GGACCTGAGGGTCTTACCTG")


haedong2.pamdiv$haedong_PAMdiv_memily <- c(paste0("ACTCGAGCCACCTGCTCTC4bpL",  #left sidecloning, paqci
                            "GGAAACAGGGGCCAGAAACAGTTTTAGAGCTAGAAATAGCAAGTTAAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGTGGCACCGAGTCGGTGCTTCTGGCCCCTGTTTCCcctTTCTGGCCCCTGTTTTGACGCGGTTCTATCTAGTTACGCGTTAAACCAACTAGAAA", #DNMT1 pegRNA
                            "TTTTTTT" ,
                            "tapebarcod",
                            "GGAAACAGGGGCCAGAAACAaGGGCCAGAAACAtGGGCCAGAAACAcGGGCCAGAATA", #dmnt1 threeMtape pam div
                            "4bpRGAGAGCAGGTGGGCCGGCC") #right sidecloning, paqci
                     ,
                     paste0("ACTCGAGCCACCTGCTCTC4bpL",  #left sidecloning, paqci
                            "GGACCTGAGGGTCTTACCTGGTTTTAGAGCTAGAAATAGCAAGTTAAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGTGGCACCGAGTCGGTGCGTAAGACCCTCAGGTCCcacGTAAGACCCTCAGGTTTGACGCGGTTCTATCTAGTTACGCGTTAAACCAACTAGAAA", #RNF2 pegRNA
                            "TTTTTTT" ,
                            "tapebarcod",
                            "GGAC CTGAGGGTCTTACCTGcGGGTCTTACCTGgGGGTCTTACCTGtGGGTCTTACAA", #rnf2 threeMtape pam div
                            "4bpRGAGAGCAGGTGGGCCGGCC")
)

haedong2.pamdiv$barcode3n.NGG <- c("agg", "ctc")

#haedongs 3n inserts: atg gta aaa ggg cct cac (revcomp)



#################################################################################################################################################################################################################################
#### Bind controls together!


#POSITIVE CONTROLS
#give them these columns, if available
#colnames(df) <- c("Name.ID", "key", "pegrnaspacer", "3mTAPE", "RTT", "PBS", "3nBC", "wholepegRNA", "oligo", "RealID")




#Choi 48 original designs almost pefect as is, in our cloning oligo structure 

efd3$KEY <- "in_the_RTT_col"

ChoiOG <- efd3[,c(
                 "ID",
                 "KEY", #NOTE - THERe IS NO 'KEY', it's in the COLUMN RTTKEY
                 "protospacer",
                 "threemTAPE",
                 "RTTKEY",
                 "PBS",
                 "barcode2n",
                 "pegRNA_original",
                 "originaldesigns_newoligostructureBARCODED"
               )] #need to get the barcode 2n written out!!

ChoiOG$RealID <- paste0(ChoiOG$ID, "-ChoiOG")
colnames(ChoiOG) <- c("Name.ID", "key", "pegrnaspacer", "3mTAPE", "RTT", "PBS", "3nBC", "wholepegRNA", "oligo", "RealID")




#Choi original spacers, in OUR memily style of pegRNA and threeMtape

efd3$memily_wholepegrna <- "in_the_oligo_column"

ChoiMemily <- efd3[,c(
  "ID",
  "KEY", #NOTE - THERe IS NO 'KEY', it's in the COLUMN RTTKEY
  "protospacer",
  "threemTAPE",
  "RTTKEY",
  "PBS",
  "barcode3n",
  "memily_wholepegrna",  #NOT IT'S IN TH OLIGO COLUMN!
  "originaldesigns_fullMemily"
)] #need to get the barcode 2n written out!!

ChoiMemily$ID <- sub("^2Npeg-3x", "", ChoiMemily$ID)

ChoiMemily$RealID <- paste0(ChoiMemily$ID, "-ChoiMemily")

colnames(ChoiMemily) <- c("Name.ID", "key", "pegrnaspacer", "3mTAPE", "RTT", "PBS", "3nBC", "wholepegRNA", "oligo", "RealID")



#Choi's original 48 designs, in our style of pegRNA and with PAM DIVERSE 3mTAPEs
efd3.pamdiv.oligos$key <- "in_the_RTT_column"
efd3.pamdiv.oligos$wholepegrna <- "in_the_oligo_column"

ChoiMemily.NGG <- efd3.pamdiv.oligos[,c(
  "Choi.Name",
  "key", #NOTE - THERe IS NO 'KEY', it's in the COLUMN RTTKEY
  "protospacer",
  "pamdiverse_3mTAPE",
  "RTTKEY",
  "PBS",
  "barcode3n.NGG",
  "wholepegrna",  #NOT IT'S IN TH OLIGO COLUMN!
  "PAMdiv_NGGfullMemily"
)]


ChoiMemily.NGG$ID <- paste0(ChoiMemily.NGG$Choi.Name, "-ChoiMemily.NGG")
colnames(ChoiMemily.NGG) <- c("Name.ID", "key", "pegrnaspacer", "3mTAPE", "RTT", "PBS", "3nBC", "wholepegRNA", "oligo", "RealID")






#haedong 2 designs, going to be lazy for time, bc these are so few

#give them fake columns



haedong2$key <- "in_the_oligo"
haedong2$`3mTAPE` <- "in_the_oligo"
haedong2$RTT <- "in_the_oligo"
haedong2$PBS <- "in_the_oligo"
haedong2$wholepegrna <- "in_the_oligo"


#First, in our cloning oligo structure 

HKog <- haedong2[,c("ID", "key", "pegrnaspacer", "3mTAPE", "RTT", "PBS", "barcode2n.orig", "wholepegrna", "oligos")]
HKog$RealID <- paste0(HKog$ID, "-HKOG")

colnames(HKog) <-  c("Name.ID", "key", "pegrnaspacer", "3mTAPE", "RTT", "PBS", "3nBC", "wholepegRNA", "oligo", "RealID")


#Second, Haedong original spacers, in our style of pegRNA and threeMtape
HKmemily <- haedong2[,c("ID", "key", "pegrnaspacer", "3mTAPE", "RTT", "PBS", "barcode2n.memily", "wholepegrna", "oligos_fullmemily")]
HKmemily$RealID <- paste0(HKmemily$ID, "-HKmemily")
colnames(HKmemily) <-  c("Name.ID", "key", "pegrnaspacer", "3mTAPE", "RTT", "PBS", "3nBC", "wholepegRNA", "oligo", "RealID")


#Haedong's twos, in our style of pegRNA and with PAM DIVERSE 3mTAPEs

haedong2.pamdiv$key <- "in_the_oligo"
haedong2.pamdiv$`3mTAPE` <- "in_the_oligo"
haedong2.pamdiv$RTT <- "in_the_oligo"
haedong2.pamdiv$PBS <- "in_the_oligo"
haedong2.pamdiv$wholepegrna <- "in_the_oligo"

HKmemily.NGG <- haedong2.pamdiv[,c("ID", "key", "pegrnaspacer", "3mTAPE", "RTT", "PBS", "barcode3n.NGG", "wholepegrna", "haedong_PAMdiv_memily")]
HKmemily.NGG$RealID <- paste0(HKmemily.NGG$ID, "-HKmemily.NGG")
colnames(HKmemily.NGG) <- c("Name.ID", "key", "pegrnaspacer", "3mTAPE", "RTT", "PBS", "3nBC", "wholepegRNA", "oligo", "RealID")



positive_controls <- rbind(ChoiOG, ChoiMemily, ChoiMemily.NGG, HKog, HKmemily, HKmemily.NGG)

positive_controls$design <- "positive_controls"


#################################################################################################################################################################################################################################
#### 20% NTCs!! the TAPEs are fine, but the pegRNA is scrambled!!

#MAKE IT AT LEAST 20%
#Current thought for NTCs is to have a random subset of the monomers (plus all controls) be present but with a non-targeting spacer in the pegRNA. I’ll bump the # up!
#Then, 75 each each design-1, design-3, and design-6 from our candidate_spacers.homopolymerremoved - total 225, which is about right

# we want about 240 new
# include hek3-1
# Add a new 3n barcode...??
#Resew them together with an NTC spacer from John Doench library


### Now, Resew them together with an NTC spacer from John Doench library

#Pulling these from the "CONTROLs" category from Brunello  https://www.nature.com/articles/s41467-018-07901-8#Sec26
#sup table 1
#5/22 UPDATE - OH NO. BRUNELLO IS THE HUMAN LIBRARY, BRIE IS THE MOUSE ONE. I FOUND THE BRIE NTC'S ON ADDGENE (NOT IN PUB): https://www.addgene.org/pooled-library/broadgpp-mouse-knockout-brie/ AND THEY ARE DIFF THAN THE BRUNELLO NTCs
#HOWEVER, GIVEN 1) HOW LOW OFF TARGETS LOOK IN THE PLOTS ABOVE AND 2) THESE STILLWONT TARGET TAPES 3) DONT TRUST JDOENCH TO HAVE DONE A THOROUGH JOB GENERATING THESE AND 4) IT'S THIS LATE IN THE GAME I THINK WE ARE GOOD ENOUGH, AND DON'T NEED TO DO SWAP IT OVER

brunello.seta <- read.xlsx("OneDrive - Allen Institute/SEAHUB/Analysis_Data/DesignLibs/20250422_newmonomers/seta_brunello_sansondoench2018.xlsx")
brunello.seta$set <- "A"
brunello.setb <- read.xlsx("OneDrive - Allen Institute/SEAHUB/Analysis_Data/DesignLibs/20250422_newmonomers/seta_brunello_sansondoench2018.xlsx")
brunello.setb$set <- "B"
brunello <- rbind(brunello.seta, brunello.setb)

brunello.ntc <- subset(brunello, Annotated.Gene.Symbol == 'CONTROL')


#Filter out homopolymers

brunello.ntc$homopolymer <- grepl("(A{5}|C{5}|G{5}|T{4})", brunello.ntc$sgRNA.Sequence)
brunello.ntc.homopolymerremoved <- subset(brunello.ntc, homopolymer == FALSE)

#Remove the 1st letter and make it a G. i checked, and all the other protospacers start with it

brunello.ntc.homopolymerremoved$sgRNA.Sequence.For.Us <- sub("^.", "G", brunello.ntc.homopolymerremoved$sgRNA.Sequence)



#Now I have ~800 sequences that work as NTCs fro, Brunello: brunello.ntc.homopolymerremoved$sgRNA.Sequence.For.Us 
#We only need like 250 max, how many


howmanyperdesign <- round(nrow(orthoTAPEs)/4/3, digits = 0) #take a quarter of each to be an extra fifth

negativectrls <- orthoTAPEs %>%
  group_by(design) %>%
  slice_sample(n = howmanyperdesign) %>%
  ungroup()

nrow(negativectrls)


#Resew them together with pegRNA oligo

random_NTCs_for_negativeoligos <- brunello.ntc.homopolymerremoved[sample(nrow(brunello.ntc.homopolymerremoved), nrow(negativectrls)), "sgRNA.Sequence.For.Us"]



#Now put it into the negative ctrls it together

negativectrls$NTC_spacer <- random_NTCs_for_negativeoligos

#So, how do we make the NTCs have barcodes that are different? let's just shift them down, to guarantee it's diff


n <- 3
negativectrls <- negativectrls %>%
  mutate(`3nBC.NTCs` = c(tail(`3nBC`, n), head(`3nBC`, -n)))


#Now let's check none match

table(negativectrls$`3nBC.NTCs` == negativectrls$`3nBC`) #CHECK THIS. SOME WILL MATCH!!


#Paste the NTCs together into a wholepegrna!

negativectrls$ntc_wholepegRNA <- paste0(negativectrls$NTC_spacer, "gtttAagagctagaaatagcaagttTaaataaggctagtccgttatcaacttgaaaaagtgggaccgagtcggtccT", negativectrls$RTT, negativectrls$key, negativectrls$`3nBC.NTCs`, negativectrls$PBS)



#Paste them together and now into an oligo


negativectrls$ntc_oligo <- paste0("ACTCGAGCCACCTGCTCTC4bpL",  #left sidecloning, paqci
                                  negativectrls$wholepegRNA, #pegRNA
                                                             "TTGACGCGGTTCTATCTAGTTACGCGTTAAACCAACTAGAAA",  #evopreq1
                                                             "TTTTTTT" ,
                                                             "tapebarcod",
                                  negativectrls$`3mTAPE`,
                                                             "4bpRGAGAGCAGGTGGGCCGGCC") #right sidecloning, paqci



#New NTC IDs, categories

negativectrls$category <- paste0(negativectrls$RealID, "-NTC")
negativectrls$type <- "negativecontrols"


negativectrls.formerge <- as.data.frame(negativectrls[,c("Name.ID", "key", "NTC_spacer", "3mTAPE", "RTT", "PBS", "3nBC.NTCs", "ntc_wholepegRNA", "ntc_oligo", "type", "category")])

colnames(negativectrls.formerge) <- c("Name.ID",  "key", "pegrnaspacer", "3mTAPE",  "RTT",    "PBS",   "3nBC",  "wholepegRNA", "oligo",   "design" , "RealID")



### NOW!! Now do pos controls, as negatives! probably just the EFD3 48 memily style, it's easy!!



y <- 2

ntc.posctrlconvert <- efd3 %>%
  mutate(`3nBC.NTCs` = c(tail(barcode3n, n), head(barcode3n, -n)))


#Add in some more NTC spacers

brunello.ntc.homopolymerremoved.unused <- subset(brunello.ntc.homopolymerremoved, !(sgRNA.Sequence %in% negativectrls$NTC_spacer ))

brunello.ntc.homopolymerremoved.unused_forposctrlconvert <- brunello.ntc.homopolymerremoved.unused[sample(nrow(brunello.ntc.homopolymerremoved.unused), nrow(ntc.posctrlconvert)), "sgRNA.Sequence.For.Us"]

ntc.posctrlconvert$protospacer.NTC <- brunello.ntc.homopolymerremoved.unused_forposctrlconvert



ntc.posctrlconvert$ntc.wholepegrna <- paste0(ntc.posctrlconvert$protospacer.NTC, #spacers
                                                                   "gtttAagagctagaaatagcaagttTaaataaggctagtccgttatcaacttgaaaaagtgggaccgagtcggtccT", #a:u flip scaffold with extra T
                                                                   ntc.posctrlconvert$RTTKEY,
                                                                   ntc.posctrlconvert$`3nBC.NTCs`,
                                                                   ntc.posctrlconvert$PBS)

ntc.posctrlconvert$NTC.memilyposctrlconvert.oligo <- paste0("ACTCGAGCCACCTGCTCTC4bpL",  #left sidecloning, paqci
                                                            ntc.posctrlconvert$ntc.wholepegrna ,
                                          "TTGACGCGGTTCTATCTAGTTACGCGTTAAACCAACTAGAAA",  #evopreq1
                                          "TTTTTTT" ,
                                          "tapebarcod",
                                          ntc.posctrlconvert$threemTAPE, #To note! These were too complicated to redesign to match our 4copy 3mTAPEs, so we will leave them as is the original
                                          "4bpRGAGAGCAGGTGGGCCGGCC") #right sidecloning, paqci

ntc.posctrlconvert$RealID <- paste0(cleaned <- gsub("-", "_", sub("^2Npeg-3x", "", ntc.posctrlconvert$ID)),"-NTC.efd3")
ntc.posctrlconvert$design <- "NTC.efd3"


#Now it should have all the right columns, but RTT/KEY are smooshed together!!!

ntc.posctrlconvert$key <- "in_the_RTTKEY"

NTC.efd3style <- ntc.posctrlconvert[,c("ID", "key", "protospacer.NTC", "threemTAPE"  ,"RTTKEY", "PBS", "3nBC.NTCs", "ntc.wholepegrna", "NTC.memilyposctrlconvert.oligo", "design", "RealID")]



colnames(NTC.efd3style) <- c("Name.ID", "key", "pegrnaspacer", "3mTAPE",  "RTT",    "PBS",   "3nBC",  "wholepegRNA", "oligo",   "design" , "RealID")



negativecontrols.finaldesigns <- rbind(NTC.efd3style,negativectrls.formerge )

#################################################################################################################################################################################################################################
#################################################################################################################################################################################################################################
#################################################################################################################################################################################################################################
### Bind it all together



alldesigns <- rbind(orthoTAPEs_and_hek3play,negativecontrols.finaldesigns, positive_controls )




#################################################################################################################################################################################################################################

#Check if PaqCI is in any!

#first, strip off the ends, where the GGA arms are
#then, search for the insides' paqci

alldesigns <- alldesigns %>%
  mutate(PaqCI_detect =  grepl("CACCTGC|GCAGGTG", sub("4bpRGAGAGCAGGTGGGCCGGCC$", "", sub("^ACTCGAGCCACCTGCTCTC4bpL", "", oligo)))) #STRIP THIS TO THE ENDS


#Which ones have PaqCI in them?

subset(alldesigns, PaqCI_detect == TRUE )$RealID

alldesigns.noPaqCI <- subset(alldesigns, PaqCI_detect == FALSE )

table(alldesigns.noPaqCI$design)

length(unique(alldesigns.noPaqCI$pegrnaspacer))


#################################################################################################################################################################################################################################
#QC - How often is our beloved spacer in here?

table(grepl("GGATGATGGTGAGCACGTGA", alldesigns.noPaqCI$oligo),alldesigns.noPaqCI$design )

#       design1 design3 design6 hek3playground negativecontrols NTC.efd3 positive_controls
# FALSE     394     372     366              0              281       43               139
# TRUE        1       0       0             49                1        1                 3

table(str_count(alldesigns.noPaqCI$oligo, "GGATGATGGTGAGCACGTGA"), alldesigns.noPaqCI$design)

#       design1 design3 design6 hek3playground negativecontrols NTC.efd3 positive_controls
# 0     394     372     366              0              281       43               139
# 1       0       0       0              0                0        1                 0
# 2       1       0       0             49                1        0                 3


#This is great!
# Present in Design 1 twice (once in pegRNA and once in 3mTAPE) 
# Present twice in hek39playground
# Present ONCE in NTC, because it's not in the pegRNA but it IS in the 3mTAPE
# and present three of the pos controls (choi origin, memily TGG, memily NGG)



table(nchar(alldesigns.noPaqCI$pegrnaspacer))
#  20 
# 1426 
#Yay i think we okay...

#################################################################################################################################################################################################################################
### Swap the 4 bp L and R into what's needed in the plasmid!

#4bpL is going to be CACC
#4bpR is going to be CCCG
#based on this plasmid emily designed!: https://seahub.benchling.com/s/seq-nz9mVFBkeLLngxdzoZEw?m=slm-uPLLdXxR5hDsGU7YVXHs
#we also checked this in NEB Ligase Fidelity Viewer, should be 100% ligation fidelity

alldesigns.noPaqCI$cloningoligo <- gsub("4bpR", "cccg", gsub("4bpL", "cacc", alldesigns.noPaqCI$oligo))



#################################################################################################################################################################################################################################
#What's this lib look like?

table(alldesigns.noPaqCI$design)

#################################################################################################################################################################################################################################
### Make 3 copies of each and give them all unique TAPE barcodes, so 3x tape barcodes per


#copied 3x
#"tapebarcod" NEEDS TO BE REPLACED WITH something from the barcode library generator


#### Make 3 copies of each and add 10N barcodes

#Repeat the thing 3 times, aka rbind it to itself?!

all_oligos1 <- alldesigns.noPaqCI
all_oligos2 <- alldesigns.noPaqCI
all_oligos3 <- alldesigns.noPaqCI

final <- rbind(all_oligos1,all_oligos2,all_oligos3)

#using DNA Barcodes package

#Suppose we want to generate a set of 5bp long barcodes with default settings. 
#The default enforces a minimum Hamming distance of 3 between each DNA barcode, 
#which is sufficient to correct at least one substitution error
#In default mode, the Conway lexicographic algorithm is used to generate the set. 
#Conway’s algorithm is simple and most of the time efficient enough. 
# 
barcodes <- create.dnabarcodes(n = 10, dist = 3, heuristic = "conway") #this is 488,944, a vast number

#replace the "tapebarcod" with the 10!

final$TAPEbarcodes <- sample(barcodes, nrow(final)) 

final$RealID.BC <- paste0(final$RealID, "-TAPE_", final$TAPEbarcodes)

final$finaloligo <- mapply(function(x, y) 
  sub("tapebarcod", y, x), final$cloningoligo, tolower(final$TAPEbarcodes))


#Rename the barcode column bc not all are 3N


#################################################################################################################################################################################################################################
## LAST STEP ALERT ALERT, NEED TO CHECK THIS EVERY TIME!!! RERUN ABOVE SCRIPT UNTIL ALL ARE FALSE!
#need to make sure all 3Ns are unique within-monomer! #need to check this for every monomer-diversified ones too!


table((alldesigns.noPaqCI$`3nBC`))

final <- final %>% rename(pegRNA.BC = `3nBC`)

table((final$pegRNA.BC))

#Shared by up to 100 things

#THERE ARE A LOT OF COLLISIONS

#BUT I THINK WE CAN ONLY HOPE THAT IT DOESN'T SHOW UP MUCH....?


############################################################################################################################################################################################################################################################################################################
### Output XLSX


#Only print one type of oligo to avoid confusion

write.xlsx( final[, c( "Name.ID",  "RealID",  "RealID.BC","design", "key", "pegrnaspacer", "3mTAPE", "RTT", "PBS", "pegRNA.BC", "wholepegRNA", "PaqCI_detect", "TAPEbarcodes", "finaloligo")],
            "OneDrive - Allen Institute/SEAHUB/Analysis_Data/DesignLibs/20250422_newmonomers/20250528_output_expanded_monomersTAPEpegRNAs.xlsx")


#need to make a version of this that writes out the expected edit?
#it's gonna be a BEAST to analyze!!!



# #Random QC
# 
# length(unique(final$pegrnaspacer))
# 
# write.xlsx(as.data.frame(unique(final$pegrnaspacer)),
#           "OneDrive - Allen Institute/SEAHUB/Analysis_Data/DesignLibs/20250422_newmonomers/20250521_expanded_pegRNA_uniquespacersonly.xlsx")
# 
# 
# #Emily's Only
# 
# table(subset(final, grepl("SyntheticEmily", Name.ID))$design)
# 
# write.xlsx(as.data.frame(unique(subset(final, grepl("SyntheticEmily", Name.ID))$pegrnaspacer)),
#            "OneDrive - Allen Institute/SEAHUB/Analysis_Data/DesignLibs/20250422_newmonomers/20250521_expanded_pegRNA_uniquespacersonly.EmilyOnly.xlsx")
# 
# 
# 
# # CRISPRoff (needs to be incorporated to the above)
# # I put in the 
# 
# forcrisproff <- data.frame("forcrisproff" = unique(paste0(final$pegrnaspacer, "tgg")))
# 
# 
# write.csv( forcrisproff[,c("forcrisproff")],
#             "OneDrive - Allen Institute/SEAHUB/Analysis_Data/DesignLibs/20250422_newmonomers/20250519_forcrisproff.csv")
# 

#   
# fortwist <- read.xlsx("OneDrive - Allen Institute/SEAHUB/Analysis_Data/DesignLibs/20250422_newmonomers/20250522_output_expanded_monomersTAPEpegRNAs.xlsx")
# 
# fortwist$length <- nchar(fortwist$finaloligo)
# 
# 
# fortwist$noevopreq <- grepl( "TTGACGCGGTTCTATCTAGTTACGCGTTAAACCAACTAGAAA",fortwist$finaloligo)
# 
# table(subset(fortwist, noevopreq == FALSE)$Name.ID)
