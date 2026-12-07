--
  title: "00. DADA2 Processing and Taxonomic Assignment"
author: "Sandra Elena Rivas-Morales"
date: "`r Sys.Date()`"
output:
  html_document:
  toc: true
toc_float: true
number_sections: true
---
  
  # Overview
  
  This workflow processes raw paired-end 16S rRNA V3–V4
amplicon sequencing data using the DADA2 pipeline.

The objective is to generate high-quality amplicon
sequence variants (ASVs), assign taxonomy using the
SILVA reference database, and export the datasets
required for downstream taxonomic, functional, and
network analyses.

Two independent sequencing runs were processed and
merged after denoising. The resulting ASV table,
taxonomic assignments, representative sequences, and
BIOM files constitute the primary inputs for all
subsequent analyses.

# Manuscript Mapping

Materials and Methods

DA Extraction, Amplicon Sequencing, and Raw Sequence
Processing

Outputs generated in this workflow are used by:
  
  - 01_taxonomic_composition.Rmd
- 02_functional_profiles.Rmd
- 04_functional_modules.Rmd
- 05_network_inference.Rmd
- 06_core_microbiome.Rmd

# Input Files
| File | Description |
|----------|---------|
| Run1 FASTQ files | Paired-end V3–V4 sequences from the first sequencing run |
| Run2 FASTQ files | Paired-end V3–V4 sequences from the second sequencing run |
| sample_metadata.csv | Sample metadata table |
| SILVA v138.2 training set | Reference database for taxonomic assignment |


  # Output Files
  
| File | Description |
|---------|----------|
| ASV_tableDADA.csv | ASV abundance table |
| tax_ID.tsv | Taxonomic classification table |
| repseqFIRE.fasta | Representative sequences |
| fire.biom | BIOM table for downstream analyses |
  | otu_map.csv | Mapping between ASV identifiers and representative sequences |


#### LOAD LIBRARIES ####
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install("dada2")
library (dada2)

#### LOAD DATA ####
#GALEANA (RUN1)
path <- "C:/Users/PC-1/Documents/MICROBIOMA/GALEANA" # CHANGE ME to the directory containing your demultiplexed forward-read fastqs
work_dir <- "C:/Users/PC-1/Documents/MICROBIOMA/GALEANA"
setwd(work_dir)

lecturasF <- sort(list.files(path, pattern = "R1.fastq", full.names = TRUE))
lecturasR <- sort(list.files(path, pattern = "R2.fastq", full.names = TRUE))
#####################################################
#arteaga y santiago (RUN2)

pathR2 <- "C:/Users/PC-1/Documents/MICROBIOMA/RUN2" # CHANGE ME to the directory containing your demultiplexed fastqs
work_dirR2 <- "C:/Users/PC-1/Documents/MICROBIOMA/RUN2"
setwd(work_dirR2)
lecturasR2F <- sort(list.files(pathR2, pattern = "R1.fastq", full.names = TRUE))
lecturasR2R <- sort(list.files(pathR2, pattern = "R2.fastq", full.names = TRUE))

#### RAW READS PROCESSING #######
#### Sample names extraction ####
#GALEANA
nombres_muestras <- sapply(strsplit(basename(lecturasF), "_"), `[`,1)
nombres_muestras <- sapply(strsplit(basename(lecturasR), "_"), `[`,2)

#RUN2
nombres_muestrasR2 <- sapply(strsplit(basename(lecturasR2F), "_"), `[`,1)
nombres_muestrasR2 <- sapply(strsplit(basename(lecturasR2R), "_"), `[`,2)


#### Quality graphs ####
#GALEANA
plotQualityProfile(lecturasF[1:4])
plotQualityProfile(lecturasR[1:4])

#RUN2
plotQualityProfile(lecturasR2F[1:4])
plotQualityProfile(lecturasR2R[1:4])

#### Trimming ####
#GALEANA
filtF <- file.path (work_dir, "filtered", paste0(nombres_muestras, "F_filt.fastq.gz"))
filtR <- file.path (work_dir, "filtered", paste0(nombres_muestras, "R_filt.fastq.gz"))

filt_fwd <- file.path("filtered", paste0("filt_", sub(".fastq", "_fwd.fastq", basename(lecturasF)))) 
#Error: objeto 'fwd_reads' no encontrado --> SE SUSTITUYO NOMBRE DE OBJETO POR "lecturasF"
filt_rev <- file.path("filtered", paste0("filt_", sub(".fastq", "_rev.fastq", basename(lecturasR))))

names(filtF) <- nombres_muestras
names(filtR) <- nombres_muestras

#FILTRADO
out <- filterAndTrim(lecturasF,filtF,lecturasR,filtR,
                     truncLen = c(321, 281),
                     maxN = 0,
                     maxEE = c(2,2),
                     truncQ = 2, #en big data es 11
                     rm.phix = TRUE,
                     compress = TRUE,
                     verbose = TRUE, #para que informe progreso
                     multithread = TRUE
)

#RESULTADO 28/02/25
#Creating output directory: C:/Users/PC-1/Documents/MICROBIOMA/GALEANA/filtered
#Multithreading has been DISABLED, as forking is not supported on .Platform$OS.type 'windows'
#Read in 405693 paired-sequences, output 351548 (86.7%) filtered paired-sequences.
#Read in 263017 paired-sequences, output 224648 (85.4%) filtered paired-sequences.
#Read in 276539 paired-sequences, output 239385 (86.6%) filtered paired-sequences.
#Read in 289491 paired-sequences, output 247316 (85.4%) filtered paired-sequences.
#Read in 186754 paired-sequences, output 158803 (85%) filtered paired-sequences.
#Read in 272940 paired-sequences, output 232306 (85.1%) filtered paired-sequences.

filt_fwd <- file.path("filtered", paste0("filt_", sub(".fastq", "_fwd.fastq", basename(lecturasF)))) 
filt_rev <- file.path("filtered", paste0("filt_", sub(".fastq", "_rev.fastq", basename(lecturasR))))
#####################################################
#RUN2
filtR2F <- file.path (work_dirR2, "filtered", paste0(nombres_muestrasR2, "F_filt.fastq.gz"))
filtR2R <- file.path (work_dirR2, "filtered", paste0(nombres_muestrasR2, "R_filt.fastq.gz"))

filt_R2fwd <- file.path("filtered", paste0("filt_", sub(".fastq", "_fwd.fastq", basename(lecturasR2F)))) 
#Error: objeto 'fwd_reads' no encontrado --> SE SUSTITUYO NOMBRE DE OBJETO POR "lecturasF"
filt_R2rev <- file.path("filtered", paste0("filt_", sub(".fastq", "_rev.fastq", basename(lecturasR2R))))

names(filtR2F) <- nombres_muestrasR2
names(filtR2R) <- nombres_muestrasR2

#FILTRADO
outR2 <- filterAndTrim(lecturasR2F,filtR2F,lecturasR2R,filtR2R,
                     truncLen = c(321, 281),
                     maxN = 0,
                     maxEE = c(2,2),
                     truncQ = 2, #en big data es 11
                     rm.phix = TRUE,
                     compress = TRUE,
                     verbose = TRUE, #para que informe progreso
                     multithread = TRUE
)

#RESULTADO 24/03/25 3:45PM - 3:55PM
#Read in 93471 paired-sequences, output 66873 (71.5%) filtered paired-sequences.
#Read in 62784 paired-sequences, output 43969 (70%) filtered paired-sequences.
#Read in 80939 paired-sequences, output 56940 (70.3%) filtered paired-sequences.
#Read in 101479 paired-sequences, output 71736 (70.7%) filtered paired-sequences.
#Read in 96005 paired-sequences, output 67918 (70.7%) filtered paired-sequences.
#Read in 53478 paired-sequences, output 37747 (70.6%) filtered paired-sequences.
#Read in 56656 paired-sequences, output 40697 (71.8%) filtered paired-sequences.
#Read in 116503 paired-sequences, output 81702 (70.1%) filtered paired-sequences.
#Read in 83901 paired-sequences, output 58644 (69.9%) filtered paired-sequences.
#Read in 44683 paired-sequences, output 30219 (67.6%) filtered paired-sequences.

filt_R2fwd <- file.path("filtered", paste0("filt_", sub(".fastq", "_fwd.fastq", basename(lecturasR2F)))) 
filt_R2rev <- file.path("filtered", paste0("filt_", sub(".fastq", "_rev.fastq", basename(lecturasR2R))))


#### Error Learning ####
#GALEANA
errF <-learnErrors(filtF,multithread = T)
#112846908 total bases in 351548 reads from 1 samples will be used for learning the error rates.
#03/03/25 11:00 AM - 04/03/2025 11:25 am
errR <-learnErrors(filtR,multithread = T)
#161911076 total bases in 576196 reads from 2 samples will be used for learning the error rates.
#04/03/25 11:30 AM - 05/03/2025 10:34 AM
plotErrors(errF,nominalQ = T)
plotErrors(errR,nominalQ = T)

#####################################################
#RUN2

errR2F <-learnErrors(filtR2F,multithread = T)
#inicio 10:15 am - 12:15 pm
#110803743 total bases in 345183 reads from 6 samples will be used for learning the error rates
errR2R <-learnErrors(filtR2R,multithread = T)
#inicio 12:1 pm - 1:40
#108432280 total bases in 385880 reads from 7 samples will be used for learning the error rates.

#### Sample inference ####
#GALEANA
dadaFs <- dada(filtF, err = errF, multithread = T)
#24/03/25
#Sample 1 - 351548 reads in 212022 unique sequences.
#Sample 2 - 224648 reads in 134236 unique sequences.
#Sample 3 - 239385 reads in 149263 unique sequences.
#Sample 4 - 247316 reads in 161502 unique sequences.
#Sample 5 - 158803 reads in 112701 unique sequences.
#Sample 6 - 232306 reads in 150112 unique sequences.
dadaRs <- dada(filtR, err = errR, multithread = T)
# 24/03/25
#inicio 2:07 pm - 3:17
#Sample 1 - 351548 reads in 238618 unique sequences.
#Sample 2 - 224648 reads in 153342 unique sequences.
#Sample 3 - 239385 reads in 169874 unique sequences.
#Sample 4 - 247316 reads in 182840 unique sequences.
#Sample 5 - 158803 reads in 122781 unique sequences.
#Sample 6 - 232306 reads in 168398 unique sequences.

##opcion de DADA2 BIG DATA:
# Sample inference and merger of paired-end reads
mergers <- vector("list", length(nombres_muestras))
names(mergers) <- nombres_muestras

#hace DEREPLICATION y DENOISING en cada archivo (forward y reverse) y luego los junta:
for(sam in nombres_muestras) {
  cat("Processing:", sam, "\n")
  derepF <- derepFastq(filtF[[sam]])
  ddF <- dada(derepF, err=errF, multithread=TRUE)
  derepR <- derepFastq(filtR[[sam]])
  ddR <- dada(derepR, err=errR, multithread=TRUE)
  merger <- mergePairs(ddF, derepF, ddR, derepR)
  mergers[[sam]] <- merger
}
#25/03/25 INICIO 3:30 pm - 26/03/25 11:50 am
#Processing: 1V3V4 
#Sample 1 - 351548 reads in 212022 unique sequences.
#Sample 1 - 351548 reads in 238618 unique sequences.
#Processing: 2V3V4 
#Sample 1 - 224648 reads in 134236 unique sequences.
#Sample 1 - 224648 reads in 153342 unique sequences.
#Processing: 3V3V4 
#Sample 1 - 239385 reads in 149263 unique sequences.
#Sample 1 - 239385 reads in 169874 unique sequences.
#Processing: 4V3V4 
#Sample 1 - 247316 reads in 161502 unique sequences.
#Sample 1 - 247316 reads in 182840 unique sequences.
#Processing: 5V3V4 
#Sample 1 - 158803 reads in 112701 unique sequences.
#Sample 1 - 158803 reads in 122781 unique sequences.
#Processing: 6V3V4 
#Sample 1 - 232306 reads in 150112 unique sequences.
#Sample 1 - 232306 reads in 168398 unique sequences.

rm(derepR2F); rm(derepR2R) #REMOVER ARCHIVOS

# Construct sequence table and remove chimeras
seqtabR1 <- makeSequenceTable(mergers)
saveRDS(seqtabR1, "C:/Users/PC-1/Documents/MICROBIOMA/DADA2digdata/seqtabR1.rds") # CHANGE ME to where you want sequence table saved

#####################################################
#RUN2

# Sample inference and merger of paired-end reads
mergersr2 <- vector("list", length(nombres_muestrasR2))
names(mergersr2) <- nombres_muestrasR2


##opcion de DADA2 BIG DATA:
#hace DEREPLICATION y DENOISING en cada archivo (forward y reverse) y luego los junta:
for(sam in nombres_muestrasR2) {
  cat("Processing:", sam, "\n")
  derepR2F <- derepFastq(filtR2F [[sam]])
  ddR2F <- dada(derepR2F, err=errR2F, multithread=TRUE)
  derepR2R <- derepFastq(filtR2R [[sam]])
  ddR2R <- dada(derepR2R, err=errR2R, multithread=TRUE)
  mergerR2 <- mergePairs(ddR2F, derepR2F, ddR2R, derepR2R)
  mergersr2[[sam]] <- mergerR2
}
#2/03/25 INICIO 2:33 PM - 
#Processing: 14V3V4 
#Sample 1 - 66873 reads in 47312 unique sequences.
#Sample 1 - 66873 reads in 57371 unique sequences.
#Processing: 15V3V4 
#Sample 1 - 43969 reads in 34690 unique sequences.
#Sample 1 - 43969 reads in 39499 unique sequences.
#Processing: 16V3V4 
#Sample 1 - 56940 reads in 43314 unique sequences.
#Sample 1 - 56940 reads in 50366 unique sequences.
#Processing: 17V3V4 
#Sample 1 - 71736 reads in 52263 unique sequences.
#Sample 1 - 71736 reads in 62321 unique sequences.
#Processing: 18V3V4 
#Sample 1 - 67918 reads in 52364 unique sequences.
#Sample 1 - 67918 reads in 60067 unique sequences.
#Processing: 19V3V4 
#Sample 1 - 37747 reads in 30365 unique sequences.
#Sample 1 - 37747 reads in 34097 unique sequences.
#Processing: 1V3V4 
#Sample 1 - 40697 reads in 32220 unique sequences.
#Sample 1 - 40697 reads in 36271 unique sequences.
#Processing: 2V3V4 
#Sample 1 - 81702 reads in 58496 unique sequences.
#Sample 1 - 81702 reads in 69269 unique sequences.
#Processing: 3V3V4 
#Sample 1 - 58644 reads in 45614 unique sequences.
#Sample 1 - 58644 reads in 52563 unique sequences.
#Processing: 4V3V4 
#Sample 1 - 30219 reads in 25500 unique sequences.
#Sample 1 - 30219 reads in 28226 unique sequences.

rm(derepR2F); rm(derepR2R) #REMOVER ARCHIVOS

# Construct sequence table and remove chimeras
seqtab <- makeSequenceTable(mergersr2)
saveRDS(seqtab, "C:/Users/PC-1/Documents/MICROBIOMA/DADA2digdata/seqtabR2.rds") # CHANGE ME to where you want sequence table saved


#### MERGE RUNS ####

# Merge multiple runs (if necessary)
st1 <- readRDS("C:/Users/PC-1/Documents/MICROBIOMA/DADA2digdata/seqtabR1.rds")
st2 <- readRDS("C:/Users/PC-1/Documents/MICROBIOMA/DADA2digdata/seqtabR2.rds")

# Add a unique suffix to the sample names in one of the sequence tables
rownames(st1) <- paste0(rownames(st1), "_1")

# Fusionar las tablas
st.all <- mergeSequenceTables(st1, st2)

# Verificar que la fusión haya sido exitosa
dim(st.all)

#### Chimera removal ####
seqtab <- removeBimeraDenovo(st.all, method="consensus", multithread=TRUE)
#INICIO 26/03/25 - FINAL 27/03/25

#### Assign taxonomy ####
## DESCARGAR SET DE CLASIFICACION: https://benjjneb.github.io/dada2/training.html 
tax <- assignTaxonomy(seqtab, "C:/Users/PC-1/Documents/MICROBIOMA/DADA2digdata/silva_nr99_v138.2_toGenus_trainset.fa.gz", multithread=TRUE)
#INICIO 27/03/25 2:23PM -   4:04 PM
#INICIO 07/04/2025 10:25 am - 11:00 am

# Write to disk
saveRDS(seqtab, "C:/Users/PC-1/Documents/MICROBIOMA/DADA2digdata/seqtab_16sam.rds") # CHANGE ME to where you want sequence table saved
saveRDS(tax, "C:/Users/PC-1/Documents/MICROBIOMA/DADA2digdata/tax_16sam.rds") # CHANGE ME ...



#####################################################
#####################################################
#################### PHYLOSEQ ######################
#https://www.castrolab.org/teaching/data_analysis/intro-phyloseq.html
##instalar paquetes
BiocManager::install("phyloseq")
library(phyloseq)

## Leémos la ASV_TABLE del análisis por DADA2
(readRDS("C:/Users/PC-1/Documents/MICROBIOMA/DADA2digdata/seqtab_16sam.rds") -> psd)
str(psd)

#cargar metadatos
metadatos <- read.csv("C:/Users/PC-1/Documents/MICROBIOMA/DADA2digdata/sample_metadata.csv", row.names = 1)  # <-- usa la primera columna como nombres de muestra


##Convertir a objeto phyloseq
# AVS_table
otu <- otu_table(psd, taxa_are_rows = FALSE)  # Si las ASVs están en columnas
otu <- t(otu)  # transponer
otu <- otu_table(otu, taxa_are_rows = TRUE)  # volver a declarar correctamente

#TAXONOMY
tax_data <- readRDS("C:/Users/PC-1/Documents/MICROBIOMA/DADA2digdata/tax_16sam.rds")
# Asegúrate que ambas tablas tienen los mismos nombres
all(rownames(tax_data) %in% rownames(otu))  # debe dar TRUE
all(rownames(otu) %in% rownames(tax_data))  # también debe ser TRUE
rownames(tax_data) <- rownames(otu) #para asegurarse que los nombres de las secuencias coincidan
#convierte a objeto
AssTax <- tax_table(tax_data)  # Convierte en formato phyloseq

#METADATOS
#convertir a objeto
meta <- sample_data(metadatos)  # Si tienes un metadata
# Asegúrate que ambas tablas tienen los mismos nombres
all(sample_names(otu) %in% sample_names(meta))  # TRUE



########### Build phyloseq object ###########
PHYLOBJ <- phyloseq(otu, AssTax, meta)
PHYLOBJ

########### Change sample names ##########
# Ver nombres actuales
sample_names(PHYLOBJ)

# Si quieres usar una columna del sample_data como nuevos nombres:
nuevos_nombres <- sample_data(PHYLOBJ)$LAB_TAG
sample_names(PHYLOBJ) <- nuevos_nombres

########### Quality control ####
install.packages("kableExtra")

library(kableExtra)
library(dplyr)
library(knitr)
library(ggplot2)
library(ggpubr)
library(microbiome)

# Computamos prevalencia para cada feature y la guardamos en un data frame
prevdf = apply(X = otu_table(PHYLOBJ),
               MARGIN = ifelse(taxa_are_rows(PHYLOBJ), yes = 1, no = 2),
               FUN = function(x){sum(x > 0)})
# Le agregamos la taxonomía
prevdf = data.frame(Prevalence = prevdf,
                    TotalAbundance = taxa_sums(PHYLOBJ),
                    tax_table(PHYLOBJ))

plyr::ddply(prevdf, "Phylum", function(df1){cbind(mean(df1$Prevalence),sum(df1$Prevalence))}) -> dfprev
kable(dfprev)

#phylums con baja prevalencia (1 read x taxa):
#Calditrichota
#Candidatus Eremiobacterota
#Dadabacteria
#Spirochaetota

# Definimos taxa a filtrar
filterPhyla = c("Calditrichota", "Candidatus Eremiobacterota", "Dadabacteria", "Spirochaetota", NA)

# Procedemos a filtrar
(phylobjFIL = subset_taxa(PHYLOBJ, !Phylum %in% filterPhyla))

# Además aprovechamos a remover taxa que no corresponde a microorganismos como cloroplastos, mitocondrias y otros
filterEXTRAS <- c("Chloroplast", "Mitochondria", "Eukaryota", "Incertae Sedis")
psd1 <- subset_taxa(phylobjFIL, !Kingdom %in% filterEXTRAS)
psd1 <- subset_taxa(phylobjFIL, !Phylum %in% filterEXTRAS)
psd1 <- subset_taxa(phylobjFIL, !Class %in% filterEXTRAS)
psd1 <- subset_taxa(phylobjFIL, !Order %in% filterEXTRAS)
psd1 <- subset_taxa(phylobjFIL, !Family %in% filterEXTRAS)
psd1 <- subset_taxa(phylobjFIL, !Genus %in% filterEXTRAS)

# Filtramos taxa de acuerdo a un umbral de número medio de _read counts_, en este caso 1e-5
psd2 <- filter_taxa(psd1, function(x) mean(x) > 1e-5, TRUE)
#Se retiene solo si el promedio es mayor a 1e-5 (0.00001). Este umbral es muy pequeño, así que estás eliminando únicamente las taxas extremadamente raras o poco abundantes, probablemente para reducir ruido.
psd3 <- psd2 # se cancelo el siguiente paso porque reducia el numero de secuencias por muestra y eso podria afectar el resultado de los indices de diversidad.

# También podemos remover taxa que no se observe más de 2 veces en al menos 10% de las muestras
#psd3 <- filter_taxa(psd2, function(x) sum(x > 2) > (0.1*length(x)), TRUE)

#Detectar cuales muestras tienen menos de 1000 reads
sum(sample_sums(psd3) <= 1000) # 2 muestras tienen menos de 1000 reads
which(sample_sums(psd3) <= 1000) # S3M6SAmi   S4SArt --> las muestras pertenecen a las muestras sanas, no se pueden eliminar, sera necesario conservarlas e interpretear los resultados con precaución.
sort(sample_sums(psd3), decreasing = TRUE)  # De mayor a menor
#M6SGal    M1QGal    M4SGal    M5SGal    M3QGal    M2QGal    S2SArt  S2M3QAmi 
#16451     14678     14070     13953     13924     12912      6357      5799 
#S1M1QTAmi S1M2QTAmi  S2M4QAmi    S3QArt    S1QArt  S3M5SAmi    S4SArt  S3M6SAmi 
#3662      3658      3486      2940      1794      1062       956       869 

# Y finalmente filtrar muestras con menos de 1000 reads
#psd4 = prune_samples(sample_sums(psd3) > 1000, psd3)

psd3

#GRAFICAR la distribucion de read counts por No de muestra
sample_sum_df <- data.frame(sum = sample_sums(psd3))

ggplot(sample_sum_df, aes(x = sum)) + 
  geom_histogram(color = "black", fill = "grey", binwidth = 2500) +
  ggtitle("Distribution of sample sequencing depth") + 
  xlab("Read counts") +
  theme(axis.title.y = element_blank()) 
#La profundidad de secuenciacion es dispar para el conjunto de muestras, esto puede provocar ruido en el analisis.

########### Change sample names ####

# Paso 1: Obtener los nombres originales (que son las secuencias largas)
original_names <- taxa_names(psd3)

# Paso 2: Crear nuevos nombres más simples, como OTU1, OTU2, ...
new_names <- paste0("seq", seq_along(original_names))

# Paso 3: Crear un dataframe para guardar la correspondencia si quieres exportarlo después
otu_map <- data.frame(ID = new_names, Sequence = original_names)

#salvar archivo de repseq en CSV
write.csv(otu_map,"C:/Users/rivas/OneDrive/Documentos/DOCTORADO/TESIS/DIVERSIDAD/DADA2/repseq.csv")

# Paso 4: Renombrar en el objeto phyloseq
taxa_names(psd3) <- new_names

##########################################################
##### EXPORT FILES ######
BiocManager::install("biomformat")
library(biomformat)

#tabla de ASV como matriz:
ASV_matrix <- as(otu_table(psd3), "matrix")

#taxonomia como dataframe:
tax_df <- as.data.frame(as(tax_table(psd3), "matrix"))

# Convertir cada fila del data frame de taxonomía en un diccionario con clave "taxonomy"
tax_metadata <- apply(tax_df, 1, function(x) list(taxonomy = as.character(x)))

# Convertir el objeto phyloseq a una tabla biom
biom_obj <- make_biom(data = ASV_matrix, observation_metadata = tax_metadata)

# Guardar el objeto biom en un archivo .biom
write_biom(biom_obj, "C:/Users/rivas/OneDrive/Documentos/DOCTORADO/TESIS/DIVERSIDAD/DADA2/fire.biom")

##### Extract ASV table in CSV #####
#convertir a dataframe para downstream analysis
ASV_table <- as.data.frame(otu_table(psd3))

#salvar archivo de frecuencias en CSV
write.csv(ASV_table,"C:/Users/rivas/OneDrive/Documentos/DOCTORADO/TESIS/DIVERSIDAD/DADA2/ASV_tableDADA.csv")


##### Extract repseq #####

library(Biostrings)

#dataframe correspondencias: otu_map
# crear objeto DNAStringSet desde data.frame:
rep_seqs <- DNAStringSet(otu_map$Sequence)

# Asignar los nombres de identificación (seq1, seq2, etc.)
names(rep_seqs) <- otu_map$ID

#esportar como archivo fasta
writeXStringSet(rep_seqs, filepath = "C:/Users/rivas/OneDrive/Documentos/DOCTORADO/TESIS/DIVERSIDAD/DADA2/repseqFIRE.fasta")

##### Extract Tax_ID #####
# Extrae la tabla de taxonomía
taxID_table <- tax_table(psd3)

# Muestra las primeras filas de la tabla de taxonomía para verificar su estructura
head(taxID_table)

# Exportar la tabla de taxonomía a un archivo TSV
write.table(taxID_table, file = "tax_ID.tsv", sep = "\t", quote = FALSE, col.names = NA)



