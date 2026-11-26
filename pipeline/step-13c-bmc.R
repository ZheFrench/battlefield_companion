suppressPackageStartupMessages({

library(SpatialExperiment)
library(glue)
library(ggplot2)
library(data.table)
library(colorspace)#https://colorspace.r-forge.r-project.org/articles/colorspace.html
library(scran) # Feature selection (getTopHVGs)
library(scater) # Dimensionality reduction + plot
library(ggspavis)
library(bluster) # Clustering Methods Bioconductor
library(scry) # Small-Count Analysis Methods for High-Dimensional Data
library(patchwork)
library(ggpubr)
library(circlize)
library(ComplexHeatmap)
library(purrr)
library(tidyr)
library(harmony)
library(dplyr)
library(extrafont)
library(fs)
library(here)
library(furrr)
library(RANN)
})


source("config.R")
source("./functions.R")
prop  <- 0.2
step.name <- "step13c-bmc"

cfg   <- getOption("project.cfg")

base.dir <- glue("{cfg$paths$project_root}/{cfg$paths$input}/")
output.dir.name <- glue("{cfg$paths$project_root}/{cfg$paths$output}/")
graph.dir <- glue("{output.dir.name}{step.name}/")
file.cutoff <- glue("{cfg$threshold}")

# Create graph directory if it doesn't exist
if (!dir.exists(graph.dir)) {
  dir.create(graph.dir, recursive = TRUE)
}

print(base.dir)
print(output.dir.name)
print(graph.dir)
print(file.cutoff)

thresholds <- fread(glue ("{base.dir}{file.cutoff}"),sep="\t",data.table=F)
samples <- unname(thresholds$ID)


args = commandArgs(trailingOnly=TRUE)
start.idx.sample <- as.numeric(args[1]) 
end.idx.sample   <- as.numeric(args[2]) 
cores   <- as.numeric(args[3]) 


plan(multisession, workers = cores)  # adapte le nombre de workers

paths <-  paste(glue("{output.dir.name}"),samples,sep="")
paths <-  paste(paths,"/",sep="")

pathsRaw <-  paste(paths,"step1.rds",sep="")
pathsRaw

t <- ggplot2::theme(
        strip.text = ggplot2::element_text(
        size = 8,        # <- change this number to adapt title size
        face = "bold"   # optional
      )
)

my_pal   <- c(
  "TRUE" = "red",
  "FALSE" = "green")


#3) ggplot layer
.box <- function(box_px, col="red", lty=1, lwd=1) {
  ggplot2::geom_rect(
    xmin = box_px$xmin, xmax = box_px$xmax,
    ymin = box_px$ymin, ymax = box_px$ymax,
    colour = col, fill = NA, linetype = lty, linewidth = lwd
  )
}

print("====> future_map Raw")
integrated.meta.raw <-  future_map(samples[start.idx.sample:end.idx.sample], function(x) {
  
   print(x)
   print(output.dir.name)
   path <- glue("{output.dir.name}{x}/step1.rds")
   spe <- readRDS(glue ("{path}") )
   rownames(colData(spe)) <-  paste(rownames(colData(spe)),x,sep="-")

  res <- list(
   dataframe  = as.data.frame(colData(spe))
  )
   
   rm(spe)
   gc()
   return(res)

},.progress=TRUE)


all.integrated.meta.raw <- dplyr::bind_rows(lapply(integrated.meta.raw, `[[`, "dataframe"))

# step1-filtration.rds = spe[, !discard] (cf. step-1.R) : step1.rds suffit
all.integrated.meta.raw$removed <- as.character(all.integrated.meta.raw$discard)
all.integrated.meta <- all.integrated.meta.raw[!all.integrated.meta.raw$discard, ]

colname <- "sum"
mean.umi <- tapply(all.integrated.meta[[colname]],all.integrated.meta$sample_id, mean, na.rm = TRUE)

colname <- "detected"
median.gene <- tapply(all.integrated.meta[[colname]],all.integrated.meta$sample_id, median, na.rm = TRUE)

colname <- "detected.min3"
median.gene.min3 <- tapply(all.integrated.meta[[colname]],all.integrated.meta$sample_id, median, na.rm = TRUE)
colname <- "detected.min5"
median.gene.min5  <- tapply(all.integrated.meta[[colname]],all.integrated.meta$sample_id, median, na.rm = TRUE)
# If you prefer a data.frame:
data1 <- data.frame(
 group = names(median.gene),
 median.gene = as.integer(median.gene), 
 median.gene.min3 = as.integer(median.gene.min3), 
 median.gene.min5 = as.integer(median.gene.min5), 
 mean.umi = round(as.numeric(mean.umi)), 
 row.names = NULL)



# How many cells/spots have umi == 0 ?
quantile(all.integrated.meta$detected, 0.05, na.rm = TRUE)
quantile(all.integrated.meta$detected, 0.10, na.rm = TRUE)

quantile(all.integrated.meta$sum, 0.05, na.rm = TRUE)
quantile(all.integrated.meta$sum, 0.10, na.rm = TRUE)

df_low_sum_by_sample <- all.integrated.meta %>%
  group_by(sample_id) %>%
  summarise(
    qx_sum = quantile(sum, 0.05, na.rm = TRUE),
    .groups = "drop"
  )

a1 <- ggplot(df_low_sum_by_sample,
       aes(x = reorder(sample_id, qx_sum), y = qx_sum, fill = sample_id)) +
  geom_col() +
  coord_flip() +
  labs(
    title = "",
    x = "",
    y = "sum"
  ) +
   theme(text=element_text(family="Arial", size=14), 
  axis.title.y = element_text(color = "#4d4d4d",size = 9),
  axis.line = element_line(colour = "black"),
  panel.background = element_blank(), #,legend.position="none"
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
  axis.text.x = element_text(size = 14,angle = 45,vjust = 1, hjust=1),
  legend.key.size = unit(0.4, 'cm'), #change legend key size
  legend.title = element_text(size=9, face = "bold"), #change legend title font size
  legend.text = element_text(size=10) #+guides(fill=guide_legend(ncol=1)) 
 )

df_low_detected_by_sample <- all.integrated.meta %>%
  group_by(sample_id) %>%
  summarise(
    qx_detected = quantile(detected, 0.05, na.rm = TRUE),
    .groups = "drop"
  )

head(df_low_detected_by_sample)

a2 <-  ggplot(df_low_detected_by_sample,
       aes(x = reorder(sample_id, qx_detected), y = qx_detected, fill = sample_id)) +
  geom_col() +
  coord_flip() +
  labs(
    title = "",
    x = "",
    y = "detected"
  ) +
  theme(text=element_text(family="Arial", size=14), 
  axis.title.y = element_text(color = "#4d4d4d",size = 9),
  axis.line = element_line(colour = "black"),
  panel.background = element_blank(), #,legend.position="none"
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
  axis.text.x = element_text(size = 14,angle = 45,vjust = 1, hjust=1),
  legend.key.size = unit(0.4, 'cm'), #change legend key size
  legend.title = element_text(size=9, face = "bold"), #change legend title font size
  legend.text = element_text(size=10) #+guides(fintegrated.meta.rawill=guide_legend(ncol=1)) 
 )

a3 <- ggplot(all.integrated.meta, aes(x = sum, y = detected )) +
  geom_point() +
  labs(
    x = "Total UMI (sum)",
    y = "Detected genes",
    title = "sum vs detected"
  ) +
  theme_bw()

png(file = glue("{graph.dir}Rplots-{step.name}-globalThresholds-{start.idx.sample}-{end.idx.sample}.png"),width = 11.25,height = 5,res=600,units="in",  bg = "transparent") 
print(a1|a2|a3)  +  theme(legend.position = "right") +  guides(fill=guide_legend(ncol=1))
dev.off()


pdf( glue("{graph.dir}Rplots-{step.name}-globalThresholds-{start.idx.sample}-{end.idx.sample}.pdf"),onefile = TRUE)
ggplot(as.data.frame(all.integrated.meta.raw), aes(x = `sum`)) +
    geom_histogram(bins = 100) +
    labs(
      x = "# UMI per Spot"
    ) + xlim(0, 200000)
ggplot(as.data.frame(all.integrated.meta.raw), aes(x = `sum`)) +
    geom_histogram(bins = 100) +
    labs(
      x = "# UMI per Spot"
    ) + xlim(0, 2000) 
ggplot(as.data.frame(all.integrated.meta.raw), aes(x = `detected`)) +
    geom_histogram(bins = 100) +
    labs(
      x = "# Genes per Spot"
    )
ggplot(as.data.frame(all.integrated.meta.raw), aes(x = `detected`)) +
    geom_histogram(bins = 100) +
    labs(
      x = "# Genes per Spot"
    ) + xlim(0, 1000) 
dev.off()



data2 <- table(all.integrated.meta.raw$sample_id, all.integrated.meta.raw$qc_lib_size)         
colnames(data2)  <-  paste("qc_lib_size",colnames(data2),sep="-")
data2 <- as.data.frame.matrix(data2)
data <- cbind(data1, data.frame(data2))

data2 <- table(all.integrated.meta.raw$sample_id, all.integrated.meta.raw$qc_detected)           
colnames(data2)  <-  paste("qc_detected",colnames(data2),sep="-")
data2 <- as.data.frame.matrix(data2)
data <- cbind(data, data.frame(data2))

data2 <- table(all.integrated.meta.raw$sample_id, all.integrated.meta.raw$qc_mito)           
colnames(data2)  <-  paste("qc_mito",colnames(data2),sep="-")
data2 <- as.data.frame.matrix(data2)
data <- cbind(data, data.frame(data2))

data2 <- table(all.integrated.meta.raw$sample_id, all.integrated.meta.raw$qc_loneliness)        
colnames(data2)  <-  paste("qc_loneliness",colnames(data2),sep="-")
data2 <- as.data.frame.matrix(data2)
data <- cbind(data, data.frame(data2))

data2 <- table(all.integrated.meta.raw$sample_id, all.integrated.meta.raw$discard)        
colnames(data2)  <-  paste("qc_discard",colnames(data2),sep="-")
data2 <- as.data.frame.matrix(data2)
data <- cbind(data, data.frame(data2))

if (file.exists(glue ("{base.dir}{file.cutoff}"))) {
  thresholds <- fread(glue ("{base.dir}{file.cutoff}"),sep="\t",data.table=F)

  rownames(thresholds) <- thresholds$ID
  thr.aligned <- thresholds[rownames(data), , drop = FALSE]

  # Fixation.Hours, DV200, Nb. Reads : colonnes retirées de META.Cutoffs.tsv
}
data

write.table(data,file= glue ("{graph.dir}/dataframe.stats-{start.idx.sample}-{end.idx.sample}.csv"), sep = "\t", row.names = FALSE)

all.integrated.meta.raw$cell_id <- rownames(all.integrated.meta.raw)
all.integrated.meta.raw <- all.integrated.meta.raw %>%
  left_join(thresholds, by = c("sample_id" = "ID"))
rownames(all.integrated.meta.raw) <- all.integrated.meta.raw$cell_id
all.integrated.meta.raw$cell_id <- NULL

print ("Table")
table(all.integrated.meta.raw$sample_id,all.integrated.meta.raw$removed)

# ---- Barplot des spots retirés par critère ----
# Chaque spot retiré est compté une seule fois ; s'il échoue à plusieurs critères
# il est dans "Multiple" : somme d'une barre = nombre de spots retirés.
crit.levels <- c("UMI", "Genes", "Mito", "Isolated", "Multiple")
crit.colors <- c("UMI" = "#0072B2", "Genes" = "#56B4E9", "Mito" = "#D55E00",
                 "Isolated" = "#009E73", "Multiple" = "grey60")

df.removed <- all.integrated.meta.raw %>%
  mutate(n.crit = qc_lib_size + qc_detected + qc_mito + qc_loneliness,
         criterion = case_when(
           n.crit > 1    ~ "Multiple",
           qc_lib_size   ~ "UMI",
           qc_detected   ~ "Genes",
           qc_mito       ~ "Mito",
           qc_loneliness ~ "Isolated"))

df.removed.total <- df.removed %>%
  group_by(sample_id) %>%
  summarise(total = n(), removed = sum(discard), .groups = "drop") %>%
  mutate(label = glue("{removed}\n{sprintf('%.1f', 100 * removed / total)}%"))

df.removed <- df.removed %>%
  filter(discard) %>%
  count(sample_id, criterion) %>%
  mutate(criterion = factor(criterion, levels = crit.levels))
stopifnot(sum(df.removed$n) == sum(df.removed.total$removed), !anyNA(df.removed$criterion))

# Plus grand nombre de spots retirés à gauche
sample.order <- df.removed.total$sample_id[order(df.removed.total$removed, decreasing = TRUE)]
df.removed$sample_id       <- factor(df.removed$sample_id, levels = sample.order)
df.removed.total$sample_id <- factor(df.removed.total$sample_id, levels = sample.order)

plot.removed <- ggplot(df.removed, aes(x = sample_id, y = n)) +
  geom_col(aes(fill = criterion), color = "black", linewidth = 0.3,
           position = position_stack(reverse = TRUE)) +
  geom_text(data = df.removed.total, aes(y = removed, label = label), vjust = -0.2, size = 3.7, lineheight = 0.9) +
  xlab("") + ylab("Number of removed spots") +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  scale_fill_manual(name = "Criterion", values = crit.colors) +
  theme(text = element_text(family = "Arial", size = 14),
    axis.text.x = element_text(size = 12, angle = 90, vjust = 0.5, hjust = 1),
    axis.line = element_line(colour = "black"),
    panel.background = element_blank(),
    panel.grid = element_blank(),
    legend.position = "inside",
    legend.position.inside = c(0.98, 0.98),
    legend.justification = c(1, 1),
    legend.key.size = unit(0.5, "cm"),
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 13))

png(file = glue("{graph.dir}Rplots-{step.name}-removedByCriterion-{start.idx.sample}-{end.idx.sample}.png"),width = 4.5,height = 5,res=600,units="in",  bg = "transparent")
print(plot.removed)
dev.off()


group1 <- "sample_id"
group2 <- "discard"
group3 <- "n"

# patient tum.norm Labels
freq.tibble <- all.integrated.meta %>% 
 group_by(.data[[group1]],.data[[group2]]) %>% 
 summarise(n = n()) 
colnames(freq.tibble)[1] <- group1
colnames(freq.tibble)[2] <- group2
freq.tibble
#Labels,y = n,fill = tum.norm
# Draw ggplot2 plot scaled to 1.00
#extrafont::font_import()
#extrafont::loadfonts()
# Vector of font family names
plot1 <- ggplot(freq.tibble,  aes(x = .data[[group1]], y = .data[[group3]],fill = .data[[group2]])) +
  geom_bar(position = "fill", stat = "identity",colour="black") +  coord_flip() +   xlab("") + ylab("Proportion of cells") +
  scale_fill_discrete_qualitative(name = "Discarded Spots", palette = "Dynamic") +
  theme(text=element_text(family="Arial",face = "plain", size=8), 
    axis.title.y = element_text(color = "#4d4d4d",size = 9),
    axis.line = element_line(colour = "black"),
   panel.background = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
    axis.text.x = element_text(size = 7,angle = 90,vjust = 1, hjust=1),

    axis.text.y = element_text(size = 8), #,angle = 45,
    legend.key.size = unit(0.4, 'cm'), #change legend key size
    #legend.key.height = unit(1, 'cm'), #change legend key height
    #legend.key.width = unit(1, 'cm'), #change legend key width
    legend.title = element_text(size=9, face = "bold"), #change legend title font size
    legend.text = element_text(size=10)
 ) 


freq.tibble <- freq.tibble[freq.tibble$discard==FALSE,]
freq.tibble

# Create factor column with decreasing order TRUE
freq.tibble[[group1]] <- factor(freq.tibble[[group1]], levels =freq.tibble[[group1]][order(freq.tibble[[group3]], decreasing = FALSE)])

# alpha=0.5, inside geomba
# Visualize the number of cell counts per cell
plot3 <- freq.tibble %>% 
 ggplot(aes(x = .data[[group1]],y = .data[[group3]] , fill = .data[[group1]] )  ) +
 scale_fill_discrete_qualitative(palette = "Dynamic") +
 geom_bar(position="dodge",stat="identity",color="black") +   coord_flip() +
 ylab("Number of spots") +  xlab("") +
  theme(text=element_text(family="Arial", size=14), 
    axis.title.y = element_text(color = "#4d4d4d",size = 9),
    axis.line = element_line(colour = "black"),
   panel.background = element_blank(), #,legend.position="none"
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
    axis.text.x = element_text(size = 14,angle = 45,vjust = 1, hjust=1),
    axis.text.y = element_blank(),# element_blank(), #,,
    legend.key.size = unit(0.4, 'cm'), #change legend key size
    #legend.key.height = unit(1, 'cm'), #change legend key height
    #legend.key.width = unit(1, 'cm'), #change legend key width
    legend.title = element_text(size=9, face = "bold"), #change legend title font size
    legend.text = element_text(size=10) #+guides(fill=guide_legend(ncol=1)) 
 ) +  theme(legend.position = "none")

#plot3

#png(file = glue("./res_ov/13c-Discarded-spots.png"),width = 8.25,height = 5,res=600,units="in",  bg = "transparent") 
#print(plot3) #+  guides(fill=guide_legend(ncol=1)) 
#dev.off()


# We arrange the rest as the first

group1 <- "sample_id"
group2 <- "sum"

meta.arranged <- all.integrated.meta[all.integrated.meta$discard==FALSE,]
#  group_by(.data[[group1]]) %>% 
#  mutate(sum.mean = mean(.data[[group2]])) %>% 
#  arrange(sum.mean)

# Extract distinct levels while retaining the rearranged order
#group1.ordered <- unique(meta.arranged[[group1]])

# Convert 'class' to factor to memorize current rearranged order
# there should be NO duplicated values for the 'levels' argument
#meta.arranged[[group1]] <- factor(meta.arranged[[group1]], levels=group1.ordered)

meta.arranged[[group1]] <- factor(meta.arranged[[group1]], levels =freq.tibble[[group1]][order(freq.tibble[[group3]], decreasing = FALSE)])

plot4 <- meta.arranged %>%  
  ggplot(aes(x=.data[[group1]], y=.data[[group2]],fill = .data[[group1]])) + 
  geom_violin(width = 1) +  
  coord_flip() +   xlab("") + ylab("UMI counts per spots") +
  scale_fill_discrete_qualitative(name = "Samples", palette = "Dynamic") +
  theme(text=element_text(family="Arial",face = "plain", size=14), 
    axis.title.y = element_text(color = "#4d4d4d",size = 9),
    axis.line = element_line(colour = "black"),
   panel.background = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
    axis.text.x = element_text(size = 14,angle = 45,vjust = 1, hjust=1),
    axis.text.y = element_blank(), #,angle = 45,
    legend.key.size = unit(0.4, 'cm'), #change legend key size
    #legend.key.height = unit(1, 'cm'), #change legend key height
    #legend.key.width = unit(1, 'cm'), #change legend key width
    legend.title = element_text(size=9, face = "bold"), #change legend title font size
    legend.text = element_text(size=10)
 ) +  theme(legend.position = "none")

#png(file = glue("./res_ov/13c-Distribution-umi.png"),width = 8.25,height = 5,res=600,units="in",  bg = "transparent") 
#print(plot4) #guides(fill=guide_legend(ncol=1))
#dev.off()

group1 <- "sample_id"
group2 <- "detected"
plot5 <- meta.arranged %>%  
  ggplot(aes(x=.data[[group1]], y=.data[[group2]],fill = .data[[group1]])) + 
  geom_violin(width = 1) +  
  coord_flip() +   xlab("") + ylab("Genes per spots") +
  scale_fill_discrete_qualitative(name = "Samples", palette = "Dynamic") +
  theme(text=element_text(family="Arial",face = "plain", size=14), 
    axis.title.y = element_text(color = "#4d4d4d",size = 9),
    axis.line = element_line(colour = "black"),
   panel.background = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
    axis.text.x = element_text(size = 14,angle = 45,vjust = 1, hjust=1),
    axis.text.y = element_blank(), #,angle = 45,
    legend.key.size = unit(0.4, 'cm'), #change legend key size
    #legend.key.height = unit(1, 'cm'), #change legend key height
    #legend.key.width = unit(1, 'cm'), #change legend key width
    legend.title = element_text(size=14, face = "bold"), #change legend title font size
    legend.text = element_text(size=10)
 ) 

#png(file = glue("./res_ov/13c-Distribution-genes.png"),width = 8.25,height = 5,res=600,units="in",  bg = "transparent") 
#print(plot5) +  guides(fill=guide_legend(ncol=1)) 
#dev.off()


data 
#mean.umi Nb. Reads median.gene median.gene.min3 median.gene.min5
             
group1 <- "sample_id"
group2 <- "detected.min3"

plot5a <- meta.arranged %>%  
  ggplot(aes(x=.data[[group1]], y=.data[[group2]],fill = .data[[group1]])) + 
  geom_violin(width = 1) +  
  coord_flip() +   xlab("") + ylab("Genes\n>2 UMIs per spot") +
  scale_fill_discrete_qualitative(name = "Samples", palette = "Dynamic") +
  theme(text=element_text(family="Arial",face = "plain", size=14), 
    axis.title.y = element_text(color = "#4d4d4d",size = 9),
    axis.line = element_line(colour = "black"),
   panel.background = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
    axis.text.x = element_text(size = 14,angle = 45,vjust = 1, hjust=1),
    axis.text.y = element_blank(), #,angle = 45,
    legend.key.size = unit(0.4, 'cm'), #change legend key size
    #legend.key.height = unit(1, 'cm'), #change legend key height
    #legend.key.width = unit(1, 'cm'), #change legend key width
    legend.title = element_text(size=14, face = "bold"), #change legend title font size
    legend.text = element_text(size=10)
 ) 

group1 <- "sample_id"
group2 <- "detected.min5"

plot5b <- meta.arranged %>%  
  ggplot(aes(x=.data[[group1]], y=.data[[group2]],fill = .data[[group1]])) + 
  geom_violin(width = 1) +  
  coord_flip() +   xlab("") + ylab("Genes\n>4 UMIs per spot") +
  scale_fill_discrete_qualitative(name = "Samples", palette = "Dynamic") +
  theme(text=element_text(family="Arial",face = "plain", size=14), 
    axis.title.y = element_text(color = "#4d4d4d",size = 9),
    axis.line = element_line(colour = "black"),
   panel.background = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
    axis.text.x = element_text(size = 14,angle = 45,vjust = 1, hjust=1),
    axis.text.y = element_blank(), #,angle = 45,
    legend.key.size = unit(0.4, 'cm'), #change legend key size
    #legend.key.height = unit(1, 'cm'), #change legend key height
    #legend.key.width = unit(1, 'cm'), #change legend key width
    legend.title = element_text(size=14, face = "bold"), #change legend title font size
    legend.text = element_text(size=10)
 ) 


#png(file = glue("./{cfg$paths$output}/13d-Distribution.png"),width = 11.25,height = 5,res=600,units="in",  bg = "transparent") 
#print(plot5+   scale_y_continuous(limits = c(0, 15000)) |plot5a+   scale_y_continuous(limits = c(0, 15000)) |plot5b+   scale_y_continuous(limits = c(0, 15000)) ) +  guides(fill=guide_legend(ncol=1)) 
#dev.off()


group1 <- "group"
group2 <- "Nb. Reads"
group3 <- "qc_discard.FALSE" # number of non discarded spots

# Create factor column with decreasing order TRUE
data[[group1]] <- factor(data[[group1]], levels =data[[group1]][order(data[[group3]], decreasing = FALSE)])

group3 <- "Nb. Reads"

# alpha=0.5, inside geomba
# Visualize the number of cell counts per cell
plot3a <- data %>% 
 ggplot(aes(x = .data[[group1]],y = .data[[group3]] , fill = .data[[group1]] )  ) +
 scale_fill_discrete_qualitative(palette = "Dynamic") +
 geom_bar(position="dodge",stat="identity",color="black") +   coord_flip() +
 ylab("Number of reads") +  xlab("") +
  theme(text=element_text(family="Arial", size=14), 
    axis.title.y = element_text(color = "#4d4d4d",size = 9),
    axis.line = element_line(colour = "black"),
   panel.background = element_blank(), #,legend.position="none"
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
    axis.text.x = element_text(size = 14,angle = 45,vjust = 1, hjust=1),
    axis.text.y = element_blank(),# element_blank(), #,,
    legend.key.size = unit(0.4, 'cm'), #change legend key size
    #legend.key.height = unit(1, 'cm'), #change legend key height
    #legend.key.width = unit(1, 'cm'), #change legend key width
    legend.title = element_text(size=9, face = "bold"), #change legend title font size
    legend.text = element_text(size=10) #+guides(fill=guide_legend(ncol=1)) 
 ) +  theme(legend.position = "none")

group3 <- "median.gene"

plot3b <- data %>% 
 ggplot(aes(x = .data[[group1]],y = .data[[group3]] , fill = .data[[group1]] )  ) +
 scale_fill_discrete_qualitative(palette = "Dynamic") +
 geom_bar(position="dodge",stat="identity",color="black") +   coord_flip() +
 ylab("Med # of Genes") +  xlab("") +
  theme(text=element_text(family="Arial", size=14), 
    axis.title.y = element_text(color = "#4d4d4d",size = 9),
    axis.line = element_line(colour = "black"),
   panel.background = element_blank(), #,legend.position="none"
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
    axis.text.x = element_text(size = 14,angle = 45,vjust = 1, hjust=1),
    axis.text.y = element_blank(),# element_blank(), #,,
    legend.key.size = unit(0.4, 'cm'), #change legend key size
    #legend.key.height = unit(1, 'cm'), #change legend key height
    #legend.key.width = unit(1, 'cm'), #change legend key width
    legend.title = element_text(size=9, face = "bold"), #change legend title font size
    legend.text = element_text(size=10) #+guides(fill=guide_legend(ncol=1)) 
 ) +  theme(legend.position = "none")

group3 <- "median.gene.min3"

plot3c <- data %>% 
 ggplot(aes(x = .data[[group1]],y = .data[[group3]] , fill = .data[[group1]] )  ) +
 scale_fill_discrete_qualitative(palette = "Dynamic") +
 geom_bar(position="dodge",stat="identity",color="black") +   coord_flip() +
 ylab("Med # of Genes\n > 2 UMIs") +  xlab("") +
  theme(text=element_text(family="Arial", size=14), 
    axis.title.y = element_text(color = "#4d4d4d",size = 9),
    axis.line = element_line(colour = "black"),
   panel.background = element_blank(), #,legend.position="none"
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
    axis.text.x = element_text(size = 14,angle = 45,vjust = 1, hjust=1),
    axis.text.y = element_blank(),# element_blank(), #,,
    legend.key.size = unit(0.4, 'cm'), #change legend key size
    #legend.key.height = unit(1, 'cm'), #change legend key height
    #legend.key.width = unit(1, 'cm'), #change legend key width
    legend.title = element_text(size=9, face = "bold"), #change legend title font size
    legend.text = element_text(size=10) #+guides(fill=guide_legend(ncol=1)) 
 ) +  theme(legend.position = "none")

group3 <- "median.gene.min5"

plot3d <- data %>% 
 ggplot(aes(x = .data[[group1]],y = .data[[group3]] , fill = .data[[group1]] )  ) +
 scale_fill_discrete_qualitative(palette = "Dynamic") +
 geom_bar(position="dodge",stat="identity",color="black") +   coord_flip() +
 ylab("Med # of Genes\n > 4 UMIs") +  xlab("") +
  theme(text=element_text(family="Arial", size=14), 
    axis.title.y = element_text(color = "#4d4d4d",size = 9),
    axis.line = element_line(colour = "black"),
   panel.background = element_blank(), #,legend.position="none"
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
    axis.text.x = element_text(size = 14,angle = 45,vjust = 1, hjust=1),
    axis.text.y = element_blank(),# element_blank(), #,,
    legend.key.size = unit(0.4, 'cm'), #change legend key size
    #legend.key.height = unit(1, 'cm'), #change legend key height
    #legend.key.width = unit(1, 'cm'), #change legend key width
    legend.title = element_text(size=9, face = "bold"), #change legend title font size
    legend.text = element_text(size=10) #+guides(fill=guide_legend(ncol=1)) 
 ) +  theme(legend.position = "none")

group3 <- "mean.umi"

plot3e <- data %>% 
 ggplot(aes(x = .data[[group1]],y = .data[[group3]] , fill = .data[[group1]] )  ) +
 scale_fill_discrete_qualitative(palette = "Dynamic") +
 geom_bar(position="dodge",stat="identity",color="black") +   coord_flip() +
 ylab("Mean # of UMIs") +  xlab("") +
  theme(text=element_text(family="Arial", size=14), 
    axis.title.y = element_text(color = "#4d4d4d",size = 9),
    axis.line = element_line(colour = "black"),
   panel.background = element_blank(), #,legend.position="none"
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
    axis.text.x = element_text(size = 14,angle = 45,vjust = 1, hjust=1),
    axis.text.y = element_blank(),# element_blank(), #,,
    legend.key.size = unit(0.4, 'cm'), #change legend key size
    #legend.key.height = unit(1, 'cm'), #change legend key height
    #legend.key.width = unit(1, 'cm'), #change legend key width
    legend.title = element_text(size=9, face = "bold"), #change legend title font size
    legend.text = element_text(size=10) #+guides(fill=guide_legend(ncol=1)) 
 ) +  theme(legend.position = "none")

#png(file = glue("./{cfg$paths$output}/13e-Distribution.png"),width = 8,height = 5,res=600,units="in",  bg = "transparent") 
#print(plot3a|plot3e)  + guides(fill=guide_legend(ncol=1))  
#dev.off()

#png(file = glue("./{cfg$paths$output}/13f-Distribution.png"),width = 11.25,height = 5,res=600,units="in",  bg = "transparent") 
#print(plot3b+   scale_y_continuous(limits = c(0, 10000))|plot3c+   scale_y_continuous(limits = c(0, 10000))|plot3d+   scale_y_continuous(limits = c(0, 10000)))  +  guides(fill=guide_legend(ncol=1)) 
#dev.off()

png(file = glue("{graph.dir}Rplots-{step.name}-meanMedNumbers-{start.idx.sample}-{end.idx.sample}.png"),width = 11.25,height = 5,res=600,units="in",  bg = "transparent") 
print(plot3|plot3e|plot3b)  +  theme(legend.position = "right") +  guides(fill=guide_legend(ncol=1))
dev.off()

png(file = glue("{graph.dir}Rplots-{step.name}-distribution-{start.idx.sample}-{end.idx.sample}.png"),width = 11.25,height = 5,res=600,units="in",  bg = "transparent") 
print(plot3|plot4|plot5) +  guides(fill=guide_legend(ncol=1)) 
dev.off()


c <-  theme(
   strip.background = element_rect(
     color="black",  linewidth=1.5, linetype="solid" ,fill="#FFD1DF"
     )
   )
g <-  theme(
  #text=element_text(family="Arial", size=8), 
    axis.title.y = element_text(color = "#4d4d4d",size = 14),
    axis.title.x = element_text(color = "#4d4d4d",size = 14),
    axis.line = element_line(colour = "black"),
   #panel.background = element_blank(), #,legend.position="none"
      ##  panel.grid.major.x = element_blank(),
       # panel.grid.minor.x = element_blank(),
     #   panel.grid.major.y = element_blank(),
      #  panel.grid.minor.y = element_blank(),
    axis.text.x = element_text(size = 14,angle = 90,vjust = 1, hjust=1),
    axis.text.y = element_text(size = 14),# element_blank(), #,,
    legend.key.size = unit(0.5, "in"), #change legend key size
    #legend.key.height = unit(1, 'in'),#change legend key height
    #legend.key.width = unit(1, 'in'), #change legend key width
    legend.title = element_text(size=14, face = "bold"), #change legend title font size
    legend.text = element_text(size=14)  #+     +
    #guides(fill=guide_legend(ncol=1)) 
 )  


wrapper <- function(tbl.oi,A,B,C,D,E,F){

  # retirés (TRUE, violet) dessinés en dernier, donc au-dessus
  tbl.oi <- tbl.oi[order(tbl.oi[[C]]), ]

  line_df <- tbl.oi %>%
    distinct(sample_id, vline1 = as.numeric(.data[[D]]),
    vline2 = as.numeric(.data[[E]]),
    hline1 = as.numeric(.data[[F]]))

   p <- ggplot(tbl.oi, aes(x = as.numeric(.data[[A]]),
    y = as.numeric(.data[[B]]))) +
    geom_point(size = 1.25 ,aes(color = .data[[C]])) +  
    scale_color_manual(name = "Removed", values = c("FALSE" = "black", "TRUE" = "purple")) +
    geom_vline(
      data      = line_df,
      aes(xintercept = vline2),
      linetype  = "dashed",
      color="red"
    ) +
    facet_wrap(~ sample_id)
    return(p)
}

a <- wrapper(all.integrated.meta.raw ,"sum","detected","removed","Low_UMI_COUNTS","High_UMI_COUNTS","Nb. Genes")
png(file = glue("{graph.dir}Rplots-{step.name}-multiplot--{start.idx.sample}-{end.idx.sample}.png"),width = 8,height = 6,res=600,units="in",  bg = "transparent")
print(a  + coord_cartesian(xlim = c(0, 100000)) +
     guides(color = guide_legend(override.aes = list(size = 6))) + theme_bw()  +  g + c +
    #scale_color_viridis_c()  +
    #scale_color_gradient(low=colors.setting[[1]], high=colors.setting[[2]])+
    xlab("# UMI") + ylab("# Genes")) 
dev.off()

wrapper2 <- function(tbl.oi,A,B,C,D,E,F){
  
 line_df <- tbl.oi %>%
    distinct(sample_id, vline1 = as.numeric(.data[[D]]),
    vline2 = as.numeric(.data[[E]]),
    hline1 = as.numeric(.data[[F]]))

   p <- ggplot(tbl.oi, aes(x = as.numeric(.data[[A]]),
    y = as.numeric(.data[[B]]))) +
    geom_point(size = 1.25 ,aes(color = .data[[C]])) +  
    scale_color_manual(name = "Removed", values = c("FALSE" = "black", "TRUE" = "purple")) +
    geom_vline(
      data      = line_df,
      aes(xintercept = vline1),
      linetype  = "dashed",
      color="red"
    ) +
     
     geom_vline(
      data      = line_df,
      aes(xintercept = vline2),
      linetype  = "dashed",
      color="red"
    ) +
    geom_hline(
      data      = line_df,
      aes(yintercept = hline1),
      linetype  = "dashed",
      color="red"
    ) +
    facet_wrap(~ sample_id)
    return(p)
}
plots <- lapply(
  split(all.integrated.meta.raw, all.integrated.meta.raw$sample_id),
  function(df) {
    wrapper2(df, "sum", "detected", "removed", "Low_UMI_COUNTS","High_UMI_COUNTS","Nb. Genes") +
      coord_cartesian(xlim = c(0, 425000)) +
      guides(color = guide_legend(override.aes = list(size = 12))) +
      theme_bw() + g + c +
      xlab("# UMI") + ylab("# Genes")
  }
)

ggexport(
  plotlist = plots,
  filename = glue("{graph.dir}Rplots-{step.name}-{start.idx.sample}-{end.idx.sample}-multiplot.pdf"),
  nrow = 1,
  ncol = 1
)



