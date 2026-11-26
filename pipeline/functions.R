
# Build the canonical cell-type -> color mapping used across the pipeline,
# reproducing the scheme in step-2c.R: fixed blues for "#Cc"-tagged
# patient/sample-specific clusters (see COLOR-PALETTE-TRUBETSKOY.md),
# pals::alphabet + 10 extra hardcoded colors for the rest, and a fixed grey
# for "Undefined". Deterministic given the same signature file, so any script
# that colors by cell type matches step2c's plots without re-deriving colors.
build_celltype_color_mapping <- function(signature_file) {
  annotation <- fread(signature_file, sep = ",", data.table = FALSE)
  annotation.dataframe <- data.frame(stack(as.list(annotation)))
  annotation.dataframe <- annotation.dataframe[annotation.dataframe$values != "", ]
  annotation.dataframe <- annotation.dataframe[, c("ind", "values")]
  colnames(annotation.dataframe) <- c("CELLPOP", "SYMBOL")
  annotation.dataframe$CELLPOP <- as.character(annotation.dataframe$CELLPOP)
  annotation.dataframe <- annotation.dataframe[
    annotation.dataframe$CELLPOP != "Spleen.Immune" &
    annotation.dataframe$CELLPOP != "Test" &
    annotation.dataframe$CELLPOP != "Red.Blood.Cell", ]

  unique.celltypes <- unique(annotation.dataframe$CELLPOP)
  N.cell.type <- length(unique.celltypes)

  blues11 <- c("#000019", "#00002E", "#000043", "#000058", "#00006D", "#000082",
               "#000097", "#0000AC", "#0000C1", "#0000D6", "#0000EB")
  is.blue.celltype <- grepl("#Cc", unique.celltypes, fixed = TRUE)
  if (sum(is.blue.celltype) > length(blues11)) {
    stop(glue("Not enough colors in blues11 ({length(blues11)}) for {sum(is.blue.celltype)} '#Cc' cell types."))
  }

  extra.colors <- c("#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E",
                     "#E6AB02", "#A6761D", "#666666", "#8DD3C7", "#FB8072")
  n.other.celltype <- N.cell.type - sum(is.blue.celltype)
  pal.other <- c(unname(pals::alphabet(min(n.other.celltype, 26))), extra.colors)[1:n.other.celltype]
  pal.other[pal.other == "#ffffff"] <- "#8a274a"

  pal.celltype <- character(N.cell.type)
  pal.celltype[is.blue.celltype] <- blues11[seq_len(sum(is.blue.celltype))]
  pal.celltype[!is.blue.celltype] <- pal.other

  setNames(c(pal.celltype, "#e2dbce"), c(unique.celltypes, "Undefined"))
}

# Build the Patient -> color mapping used by step-postAnnotation-cosine-heatmap.R
# (pals::watlington, one color per unique patient in first-appearance order),
# so any script coloring by Patient stays visually consistent with it.
build_patient_color_mapping <- function(patient_ids) {
  # Trié pour que l'assignation couleur -> patient soit déterministe et
  # cohérente entre scripts, quel que soit l'ordre d'apparition des patients
  # dans le vecteur d'entrée (sinon deux figures avec le même ensemble de
  # patients peuvent leur attribuer des couleurs différentes).
  unique_patients <- sort(unique(patient_ids))
  setNames(pals::watlington(length(unique_patients)), unique_patients)
}

# Build the Sample -> color mapping used to color t-SNE/PCA plots by full
# sample_id (e.g. "24G02592-7D3"), same "sorted, first-appearance-independent"
# determinism convention as build_patient_color_mapping(). Uses a qualitative
# HCL palette (not pals::watlington/alphabet, both capped around 16-26 colors)
# since sample-mode=all can have far more unique samples than patients.
build_sample_color_mapping <- function(sample_ids) {
  unique_samples <- sort(unique(sample_ids))
  setNames(colorspace::rainbow_hcl(length(unique_samples)), unique_samples)
}

# Generate indexed sample directory name (e.g., "01-23G04678-4K4")
# Takes the sample ID and returns the format with zero-padded index
make_indexed_sample_dir <- function(sample_id, all_samples) {
  idx <- which(all_samples == sample_id)
  if (length(idx) == 0) stop(glue("Sample '{sample_id}' not found in sample list"))
  idx_padded <- sprintf("%02d", idx)
  glue("{idx_padded}-{sample_id}")
}

# Parse indexed sample directory name back to sample ID
# Takes "01-23G04678-4K4" and returns "23G04678-4K4"
parse_indexed_sample_dir <- function(indexed_dir) {
  sub("^[0-9]+-", "", indexed_dir)
}

# Build a color mapping for a clinical_stuff.csv categorical column using
# colorspace::sequential_hcl, same convention as step-postAnnotation-cosine-heatmap.R's
# Site (Inferno) / Tumor.class (PuRd) colors, so any plot coloring by a
# clinical variable stays visually consistent across scripts. NA values are
# dropped (left uncolored / default grey by ggplot).
build_clinical_color_mapping <- function(values, palette) {
  cats <- unique(values[!is.na(values)])
  setNames(colorspace::sequential_hcl(length(cats), palette = palette, rev = TRUE), cats)
}

# Wrap labels matching a regex (default: two digits + "G", e.g. "23G05741-6W#2")
# in a navy blue HTML span so they stand out in a ggplot legend.
# Use together with theme(legend.text = ggtext::element_markdown()).
highlight_labels_by_pattern <- function(labels, pattern = "^[0-9]{2}G", color = "navy") {
  ifelse(grepl(pattern, labels), paste0("<span style='color:", color, "'>", labels, "</span>"), labels)
}

# Remove duplicate column names from colData
remove_duplicate_coldata <- function(spe) {
  col_data <- colData(spe)
  col_names <- colnames(col_data)
  
  if (any(duplicated(col_names))) {
    print(glue("Found duplicate colData columns: {paste(col_names[duplicated(col_names)], collapse=', ')}"))
    
    # Keep only the last occurrence of each column
    keep_idx <- !duplicated(col_names, fromLast = TRUE)
    col_data <- col_data[, keep_idx]
    
    print(glue("Removed duplicates. New columns: {paste(colnames(col_data), collapse=', ')}"))
    colData(spe) <- col_data
  }
  
  return(spe)
}
# Read a Group.Celltypes.tsv file (one column per cell-type group, member cell
# types listed below the header, ragged with blank cells) and return the member
# cell types for `group_name`. Matching is diacritic/case-insensitive.
# "all" bypasses grouping entirely and returns NULL (caller: NULL = no cluster
# filter, keep every cluster). An unknown group name is a hard error rather
# than a silent no-op, since that would otherwise look like "all" succeeded.
resolve_group_celltypes <- function(path, group_name) {
  if (identical(group_name, "all")) return(NULL)

  raw <- fread(path, sep = "\t", data.table = FALSE, encoding = "UTF-8", header = TRUE)

  norm <- function(x) tolower(iconv(x, to = "ASCII//TRANSLIT"))
  match_idx <- which(norm(colnames(raw)) == norm(group_name))

  if (length(match_idx) == 0) {
    stop(glue("Unknown cell-type group '{group_name}'. Available groups: {paste(colnames(raw), collapse=', ')} (or 'all')"))
  }

  members <- raw[[match_idx[1]]]
  members <- members[!is.na(members) & members != ""]
  unique(members)
}

# Charge un fichier de gènes custom (une colonne, Symbols ou ENSG IDs, header
# optionnel) - format attendu par --gene-list dans step-postAnnotation-gene-selection.R
# et step-postAnnotation-heatmap-classic.R (et --genes-file dans
# step-postAnnotation-embeddings-plot-expression.R).
load_custom_gene_list <- function(path) {
  raw <- fread(path, header = FALSE, data.table = FALSE)
  values <- unique(trimws(as.character(raw[[1]])))
  values <- values[values != "" & !is.na(values)]
  if (length(values) > 0 && tolower(values[1]) %in% c("symbol", "id", "ensemble_id", "gene", "genes")) {
    values <- values[-1]
  }
  is_id <- grepl("^ENSG[0-9]+$", values)
  type <- if (all(is_id)) "id" else "symbol"
  list(values = values, type = type)
}

# Résout la liste de gènes custom (Symbols ou IDs) en ENSG IDs présents dans un sample donné
resolve_custom_genes_for_sample <- function(custom_genes, sample_rowdata) {
  if (custom_genes$type == "id") {
    return(intersect(custom_genes$values, rownames(sample_rowdata)))
  }
  matched_ids <- rownames(sample_rowdata)[sample_rowdata$Symbol %in% custom_genes$values]
  unique(matched_ids)
}

# Resolve the --sample-mode CLI spec ("all" / "patient" / "filter" on a
# clinical_stuff.csv column) into the vector of sample IDs to process, plus a
# filesystem-safe tag. Preprocessing and plotting scripts call this
# independently with the same args so they derive the same output file tag
# without needing a shared run registry.
resolve_sample_selection <- function(mode, all_samples, patient = NULL,
                                      filter_column = NULL, filter_value = NULL,
                                      clinical_data = NULL) {
  if (mode == "all") {
    return(list(samples = all_samples, tag = "all"))
  }

  if (mode == "patient") {
    if (is.null(patient)) stop("--patient is required when --sample-mode=patient")
    patient_ids <- sub("-.*", "", all_samples)
    selected <- all_samples[patient_ids == patient]
    if (length(selected) == 0) stop(glue("No samples found for patient '{patient}'"))
    return(list(samples = selected, tag = glue("patient-{patient}")))
  }

  if (mode == "filter") {
    if (is.null(filter_column) || is.null(filter_value)) {
      stop("--filter-column and --filter-value are required when --sample-mode=filter")
    }
    if (!filter_column %in% colnames(clinical_data)) {
      stop(glue("Column '{filter_column}' not found in clinical data. Available: {paste(colnames(clinical_data), collapse=', ')}"))
    }
    matching <- clinical_data[!is.na(clinical_data[[filter_column]]) & clinical_data[[filter_column]] == filter_value, ]
    matching <- matching[!is.na(matching$Patient) & !is.na(matching$Sample), ]
    candidate_ids <- paste0(matching$Patient, "-", matching$Sample)
    selected <- intersect(all_samples, candidate_ids)
    if (length(selected) == 0) {
      stop(glue("No samples found where {filter_column} == '{filter_value}'"))
    }
    safe_value <- gsub("[^A-Za-z0-9]+", "-", filter_value)
    return(list(samples = selected, tag = glue("filter-{filter_column}-{safe_value}")))
  }

  stop(glue("Unknown --sample-mode '{mode}' (expected: all, patient, filter)"))
}

# Filename-safe tag for a --celltype-group value (diacritics transliterated,
# anything but alnum/dot/dash/underscore stripped).
compute_group_tag <- function(celltype_group) {
  gsub("[^A-Za-z0-9._-]", "", iconv(celltype_group, to = "ASCII//TRANSLIT"))
}

# Filename-safe tag for the gene-selection mode: a custom gene list, when
# supplied, always wins over the FC cutoff (mutually exclusive modes).
compute_gene_tag <- function(gene_list_path, fc_cutoff) {
  if (!is.null(gene_list_path) && !is.na(gene_list_path)) {
    glue("custom-{tools::file_path_sans_ext(basename(gene_list_path))}")
  } else {
    glue("FC{fc_cutoff}")
  }
}

# Combine the sample/group/gene tags into the shared output file_suffix.
# Preprocessing and plotting scripts call this independently with the same
# CLI args so they agree on file_suffix without a shared run registry.
# NB: compute_group_tag()/compute_gene_tag() are called as plain statements
# (not inlined inside the glue() string) on purpose - a global function call
# hidden inside a glue "{...}" block is invisible to future/furrr's static
# globals detection (codetools walks the parsed call, and the string content
# is opaque to it), so multisession workers fail with "could not find
# function" for anything only referenced that way. See run_pathways_moranI().
compute_file_suffix <- function(sample_tag, celltype_group, gene_list_path, fc_cutoff) {
  group_tag <- compute_group_tag(celltype_group)
  gene_tag <- compute_gene_tag(gene_list_path, fc_cutoff)
  glue("{sample_tag}__{group_tag}__{gene_tag}")
}

# Parse `--key=value` command-line args (as returned by commandArgs(trailingOnly=TRUE))
# into a named list, filling in `defaults` for any flag not supplied.
parse_named_args <- function(args, defaults = list()) {
  parsed <- defaults
  for (a in args) {
    if (!startsWith(a, "--")) next
    kv <- sub("^--", "", a)
    eq_pos <- regexpr("=", kv, fixed = TRUE)
    if (eq_pos == -1) {
      parsed[[kv]] <- TRUE
    } else {
      key <- substr(kv, 1, eq_pos - 1)
      value <- substr(kv, eq_pos + 1, nchar(kv))
      parsed[[key]] <- value
    }
  }
  parsed
}

# k : Number of neighbors to consider 6 max (hexagonal grid)
# padding : 10 #in microns
# round : 10 #in microns

polish.recursive <- function(spe,k=7,padding=10) {

    few_neighbors <-c(TRUE,FALSE)
    i <- 0
    while(sum(few_neighbors) != 0){

         # Only after having discarded the wrong ones
      coords <- spatialCoords(spe[, !colData(spe)$discard])

      # Find the 2 nearest neighbors (k=2 because k=1 is the point itself)
      nn <- nn2(coords, k = k)
      # First column = distance to self (0), so we look at columns 2:k
      neighbor_dists <- round(nn$nn.dists[, 2:k])


      neighbor_mean <- apply(neighbor_dists, 1, function(d) mean(d))

      # Choose distance threshold (e.g. ~120 µm for Visium spots)
      threshold <- round(median(neighbor_mean)) + padding
      
      rownames(neighbor_dists) <- rownames(coords)

      # Count how many neighbors are within the threshold for each point
      neighbor_count1 <- apply(neighbor_dists, 1, function(d) sum(d > threshold))
      #print(table(neighbor_count1))
      # Remove spots with more than 4 neighbors very far away
      few_neighbors <-  neighbor_count1 > 4 # set TRUE

      res <- setNames(rep(FALSE, length(colData(spe)$qc_loneliness)), rownames(colData(spe)))
      res[names(few_neighbors)] <- few_neighbors

      colData(spe)$qc_loneliness <-     colData(spe)$qc_loneliness | res

      # Intermediate DISCARDING
      colData(spe)$discard <- colData(spe)$qc_lib_size | colData(spe)$qc_detected | colData(spe)$qc_mito | colData(spe)$qc_loneliness

      #print(table(colData(spe)$qc_loneliness))
    i=i+1
    }

return(spe)

}


# k : Number of neighbors to consider 6 max (hexagonal grid)
# padding : 10 #in microns
# round : 10 #in microns
polish <- function(spe,k=7,padding=10,round=c("1","2")) {

    round <- match.arg(round)
    #print(round)
    if (is.numeric(round) || length(round) != 1L || !(round %in% c("1", "2"))) {
        stop("`round` must be either 1 or 2 (default is 1).", call. = FALSE)
    }

    # Only after having discarded the wrong ones
    coords <- spatialCoords(spe[, !colData(spe)$discard])

    # Find the 2 nearest neighbors (k=2 because k=1 is the point itself)
    nn <- nn2(coords, k = k)
    # First column = distance to self (0), so we look at columns 2:k
    neighbor_dists <- round(nn$nn.dists[, 2:k])

    #print(head(neighbor_dists))

    neighbor_mean <- apply(neighbor_dists, 1, function(d) mean(d))
    #print(median(neighbor_mean))

    # Choose distance threshold (e.g. ~120 µm for Visium spots)
    threshold <- round(median(neighbor_mean)) + padding
    #print(threshold)
    rownames(neighbor_dists) <- rownames(coords)

    if(round=="1"){
        # Count how many neighbors are within the threshold for each point
        neighbor_count1 <- apply(neighbor_dists, 1, function(d) sum(d > threshold))
        #print(table(neighbor_count1))
        # Remove spots with more than 4 neighbors very far away
        few_neighbors <-  neighbor_count1 > 4 # set TRUE
    }
    
    if(round=="2"){
       neighbor_count1 <- apply(neighbor_dists, 1, function(d) sum(d > threshold))
       #print(table(neighbor_count1))
       few_neighbors <- neighbor_count1 > 4   
    }
  
    res <- setNames(rep(FALSE, length(colData(spe)$qc_loneliness)), rownames(colData(spe)))
    res[names(few_neighbors)] <- few_neighbors
    #print(table(res))

    colData(spe)$qc_loneliness <-     colData(spe)$qc_loneliness | res
    #print(table(colData(spe)$qc_loneliness))
return(spe)

}

#
# p1 <- plot_expression(sample.dir,spe,"NBL1")
#rownames(spe[rowData(spe)$Symbol=="NBL1",])
plot_expression <- function(ID,spe,gene) {

ix <- which(rowData(spe)$Symbol == gene)
ix_name <- rowData(spe)$Symbol[ix]
ix_name

# Get gene expression values - directly extract to ensure vector
gene_expr <- logcounts(spe)[ix, ]
if (is.matrix(gene_expr)) {
  stop(glue("Multiple ENSEMBL IDs found for gene '{gene}'. Please check your annotation data."))
}

df <- as.data.frame(
  cbind(spatialCoords(spe),  #spatialCoords(spe)colData(spe)[,c("array_row","array_col")]
        expr = gene_expr))

max <-round(range(df$expr)+0.05)[2]-1
print(round(range(df$expr)+0.05))
print(max)

p1 <- ggplot(df, aes(x = pxl_col_in_fullres, y = pxl_row_in_fullres, color = expr)) +
#p1 <- ggplot(df, aes(x = array_row, y = array_col, color = expr)) +
  geom_point(size = 0.8) + 
  coord_fixed() +
  #theme_void() +
  xlab("Column") +
  ylab("Row") +
  scale_y_reverse() + 
  scale_color_gradient(low = "gray90", high = "blue", 
                       breaks = c(0,max), name = "LogCounts",
                      transform = "sqrt") + # 
  ggtitle(glue("{ix_name}")) +
  theme_bw() + 
  theme(plot.title = element_text(face = "italic"), 
        #panel.grid = element_blank(), 
        #axis.title = element_blank(), 
        #axis.text = element_blank(), 
        #axis.ticks = element_blank()
   ) 

  return(p1)
}
#



plot_signature <- function(x,spe,matrice) {

ix    <- which(rownames(matrice) == x)
score <-  as.data.frame(matrice[ix, ])
colnames(matrice) <- "signature"

spe$signature <- as.numeric(unlist(matrice))

q <- sequential_hcl(2, palette = "Plasma",  rev = FALSE)
q <- diverging_hcl(2, palette = "Red-Green",  rev = FALSE)
q <- divergingx_hcl(2, "Spectral")
q <- c("#3112c9","#ffea00")

x <- tolower(gsub("REACTOME_","",x))
x <- tools::toTitleCase(gsub("_"," ",x))
x <- str_wrap(x, width = 40)

#med 'palette' should be one of: Blue-Red, Blue-Red 2, Blue-Red 3, Red-Green, 
#Purple-Green, Purple-Brown, Green-Brown, Blue-Yellow 2, Blue-Yellow 3, Green-Orange, Cyan-Magenta, Tropic, Broc, Cork, Vik, Berlin, Lisbon, Tofino
p2 <- ggspavis::plotVisium(spe, facets=NULL,annotate = "signature",  image =FALSE,
  legend_position = "right", pal=q, show_axes = TRUE) + 
  xlab("") +
  ylab("") +
  guides(fill = guide_colorbar(title = "Signature")) + 
  ggtitle(x) + 
  theme(plot.title = element_text(size = 8), 
        #panel.grid = element_blank(), 
        #axis.title = element_blank(), 
        axis.text = element_blank()
        #axis.ticks = element_blank()
   )  + coord_fixed() 


#+ coord_equal() +  theme_void()

spe$signature <- NULL


return(p2)

}

plot_signature2 <- function(x,spe,matrice) {

ix    <- which(rownames(matrice) == x)
score <-  as.data.frame(matrice[ix, ])
colnames(score) <- "signature"

spe$signature <- as.numeric(unlist(score))

q <- sequential_hcl(2, palette = "Plasma",  rev = FALSE)
q <- diverging_hcl(2, palette = "Red-Green",  rev = FALSE)
q <- divergingx_hcl(2, "Spectral")
q <- c("#3112c9","#ffea00")

x <- tolower(gsub("REACTOME_","",x))
x <- tools::toTitleCase(gsub("_"," ",x))
x <- str_wrap(x, width = 40)

 #ggspavis::plotSpots
 #scale_color_gradientn(
 #       colors=pals::jet(),
 #       oob=scales::squish, 
 #       limits=c(-2.5, 2.5)

#med 'palette' should be one of: Blue-Red, Blue-Red 2, Blue-Red 3, Red-Green, 
#Purple-Green, Purple-Brown, Green-Brown, Blue-Yellow 2, Blue-Yellow 3, Green-Orange, Cyan-Magenta, Tropic, Broc, Cork, Vik, Berlin, Lisbon, Tofino
p2 <- ggspavis::plotVisium(spe, 
  facets=NULL,
  annotate = "signature",
  image =FALSE,
  legend_position = "right", 
  pal="turbo", 
  show_axes = TRUE) + 
  xlab("") +
  ylab("") +
  guides(fill = guide_colorbar(title = "Signature")) + 
  ggtitle(x) + 
  theme(plot.title = element_text(size = 8), 
        #panel.grid = element_blank(), 
        #axis.title = element_blank(), 
        axis.text = element_blank()
        #axis.ticks = element_blank()
   )  + coord_fixed() +
  # Handle NA values (filtered-out spots) as grey
  scale_fill_gradient(na.value = "grey85") 
#mid <-mean(spe$signature)


spe$signature <- NULL


return(p2)

}



plot_cellType2 <- function(x,spe,matrice) {

ix    <- which(rownames(matrice) == x)
score <-  as.data.frame(matrice[ix, ])
colnames(score) <- "cellType"

spe$cellType <- as.numeric(unlist(score))

q <- sequential_hcl(2, palette = "Plasma",  rev = FALSE)
q <- diverging_hcl(2, palette = "Red-Green",  rev = FALSE)
q <- divergingx_hcl(2, "Spectral")
q <- c("white","black")

x <- tolower(gsub("REACTOME_","",x))
x <- tools::toTitleCase(gsub("_"," ",x))
x <- str_wrap(x, width = 40)

 #ggspavis::plotSpots
 #scale_color_gradientn(
 #       colors=pals::jet(),
 #       oob=scales::squish, 
 #       limits=c(-2.5, 2.5)

#med 'palette' should be one of: Blue-Red, Blue-Red 2, Blue-Red 3, Red-Green, 
#Purple-Green, Purple-Brown, Green-Brown, Blue-Yellow 2, Blue-Yellow 3, Green-Orange, Cyan-Magenta, Tropic, Broc, Cork, Vik, Berlin, Lisbon, Tofino
p2 <- ggspavis::plotVisium(spe, 
  facets=NULL,
  annotate = "cellType",
  image =FALSE,
  legend_position = "right", 
  pal=q, 
  show_axes = TRUE) + 
  xlab("Row") +
  ylab("Column") +
  guides(fill = guide_colorbar(title = "cellType")) + 
  ggtitle(x) + 
  theme(plot.title = element_text(size = 8), 
        #panel.grid = element_blank(), 
        #axis.title = element_blank(), 
        axis.text = element_blank()
        #axis.ticks = element_blank()
   )  + coord_fixed() 
#mid <-mean(spe$signature)


spe$cellType <- NULL


return(p2)

}

plot_all_categories <- function(spe,matrice) {

results <- t(matrice)
new.labels <- colnames(results)[max.col(results)]

spe$category <- as.factor(new.labels)

q <- qualitative_hcl(length(unique(spe$category)), palette = "Set 2")          

p2 <- ggspavis::plotVisium(spe, 
  facets=NULL,
  annotate = "category",
  image =FALSE,
  legend_position = "right", 
  pal=q, point_size=2,
  show_axes = TRUE) + 
  xlab("") +
  ylab("") +
  #guides(fill = guide_colorbar(title = "category")) + 
  ggtitle("CellType") + 
  theme(plot.title = element_text(size = 8), 
        #panel.grid = element_blank(), 
        #axis.title = element_blank(), 
        axis.text = element_blank()
        #axis.ticks = element_blank()
   )  + coord_fixed() 
#mid <-mean(spe$signature)

spe$category <- NULL

return(p2)

}

plot_one_category_vs_rest <- function(spe,id,group) {

test <- as.data.frame(colData(spe))
print(group)
test$type <- "Other"
test[test[[group]]==id,]$type <- id
test$type <- factor(test$type, levels = c(id, "Other"))

colData(spe)$type <-test$type

p2 <- ggspavis::plotVisium(spe, 
  facets=NULL,
  annotate = "type",
  image =FALSE,
  legend_position = "right", 
  pal=c("black","#FFCC00"), point_size=0.5,
  show_axes = TRUE) + 
  xlab("Row") +
  ylab("Column") +
  ggtitle(id) + 
  guides(colour = "none") +
  theme(plot.title = element_text(size = 8), 
        #panel.grid = element_blank(), 
        #axis.title = element_blank(), 
        axis.text = element_blank()
        #axis.ticks = element_blank()
   )  + coord_fixed() 
spe$type <- NULL
return(p2)

}

plot_pages <- function(txt,spe,n,vectorElement) {

  if (is.null(vectorElement))
    return(list())
    
  list_pages <- list()
  pages <- 1
  max <- length(vectorElement)

  for(i in seq(from=1, to=max, by=n)){
    
    print(glue(">>>>> Pages: {pages} "))
    list <- list()
    v <- 1
    for (x in seq(from=i, to=i+n-1)){
      if(x > max ) break
      print(glue(".{x} Gene: {vectorElement[[x]]} "))
      list[[v]] <-  plot_expression2(txt,spe,vectorElement[[x]])
      v <- v+1
    } 
    list_pages[[pages]] <- list
    pages <- pages +1 
  }
    return(list_pages)
}



plot_weight <- function(x,spe,matrice) {

score <-  as.data.frame(matrice[x, ])
colnames(score) <- "weight"

print(str(spe))

spe$weight <- as.numeric(unlist(score))

q <- sequential_hcl(2, palette = "Plasma",  rev = FALSE)
q <- diverging_hcl(2, palette = "Red-Green",  rev = FALSE)
q <- divergingx_hcl(2, "Spectral")
q <- c("white","#4B0082")
q <- c("white","#DA70D6")

p2 <- ggspavis::plotVisium(spe, 
  facets=NULL,
  annotate = "weight",
  image =FALSE,
  legend_position = "right", 
  pal=q, 
  show_axes = TRUE) + 
  xlab("Row") +
  ylab("Column") +
  guides(fill = guide_colorbar(title = "Weight")) + 
  ggtitle(x) + 
  theme(plot.title = element_text(size = 8), 
        #panel.grid = element_blank(), 
        #axis.title = element_blank(), 
        axis.text = element_blank()
        #axis.ticks = element_blank()
   )  + coord_fixed() +
  ggplot2::scale_fill_gradientn(
        limits = c(0, 1.0),
        breaks = c(0, 0.25, 0.5, 0.75, 1.0),
        colors = q 
   )
#mid <-mean(spe$signature)

spe$weight <- NULL


return(p2)

}


plot_weight2 <- function(x,spe) {


q <- sequential_hcl(2, palette = "Plasma",  rev = FALSE)
q <- diverging_hcl(2, palette = "Red-Green",  rev = FALSE)
q <- divergingx_hcl(2, "Spectral")
q <- c("white","#4B0082")
q <- c("white","#DA70D6")

max <- round(max(spe[[x]])+0.5)
q3 <- quantile(spe[[x]], 0.75, na.rm = TRUE)

p2 <- ggspavis::plotVisium(spe, 
  facets=NULL,
  annotate = x,
  image =FALSE,
  legend_position = "right", 
  pal=q, 
  show_axes = TRUE) + 
  xlab("Row") +
  ylab("Column") +
  guides(fill = guide_colorbar(title = "Weight")) + 
  ggtitle(x) + 
  theme(plot.title = element_text(size = 8), 
        #panel.grid = element_blank(), 
        #axis.title = element_blank(), 
        axis.text = element_blank()
        #axis.ticks = element_blank()
   )  + coord_fixed() +
  ggplot2::scale_fill_gradientn(
        breaks = c(0, q3, max),
        values = rescale(c(0, q3, max)),  # force break at Q3
        limits = c(0, max),
        #oob = squish,   # keeps values in bounds
        colors = q 
   )
#mid <-mean(spe$signature)



return(p2)

}

plot_one_category_vs_rest2_in_subset <- function(spe,id,group,id.subset,subset.group) {

test <- as.data.frame(colData(spe))
print(group)
test$Major.cell.type <- "Other Cells" # Set the whole thing
test[test[[group]]==id,]$Major.cell.type <- id # Set your pop
test[test[[group]]!=id & test[[subset.group]]==id.subset ,]$Major.cell.type <- id.subset # Set the other of your clusteer

test$Major.cell.type <- factor(test$Major.cell.type, levels = c(id, id.subset,"Other Cells"))

colData(spe)$Major.cell.type <-test$Major.cell.type
q <- c("#ff940a","#77C2D0","lightgrey")
q <- c("#dd11a4","#9AD29A","lightgrey")


names(q) <- levels(test$Major.cell.type)
print(q)
p2 <- ggspavis::plotVisium(spe, 
  facets=NULL,
  annotate = "Major.cell.type",
  image =FALSE,
  legend_position = "top", 
  pal=unname(q), point_size=1.5,
  show_axes = TRUE) + 
  xlab("") +
  ylab("") +
  #ggtitle(id) + 
  theme(plot.title = element_text(size = 14,face = "bold"), 
        plot.background  = element_rect(fill = NA, color = NA),
        #panel.grid       = element_blank(),
        panel.background = element_blank(),

        axis.text = element_blank(),

        axis.line.x = element_line(colour = "black"),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),

        legend.text = element_text(size = 14),
        legend.background    = element_rect(fill = alpha("grey", 0.7)),
        legend.key.size = unit(0.1, "in"), #change legend key size
        legend.key.height = unit(0.0001, "in"), #change legend key height
        legend.key.width = unit(0.0001, "in"), #change legend key width
        legend.title = element_text(size=14, face = "bold") #change legend title font size

  ) + 
 coord_fixed() +  guides(
    colour = guide_legend(override.aes = list(size = 4)),
    fill   = guide_legend(override.aes = list(size = 4)))
spe$type <- NULL
return(p2)

}



plot_one_category_vs_rest2 <- function(spe,id,group) {

test <- as.data.frame(colData(spe))
print(group)
test$Major.cell.type <- "Other"
test[test[[group]]==id,]$Major.cell.type <- id
test$Major.cell.type <- factor(test$Major.cell.type, levels = c(id, "Other"))

colData(spe)$Major.cell.type <-test$Major.cell.type
q <- c("#ff940a","#77C2D0")
q <- c("#dd11a4","#9AD29A")


names(q) <- c(id,"Other")
print(q)
p2 <- ggspavis::plotVisium(spe, 
  facets=NULL,
  annotate = "Major.cell.type",
  image =FALSE,
  legend_position = "top", 
  pal=unname(q), point_size=1.5,
  show_axes = TRUE) + 
  xlab("") +
  ylab("") +
  #ggtitle(id) + 
  theme(plot.title = element_text(size = 14,face = "bold"), 
        plot.background  = element_rect(fill = NA, color = NA),
        #panel.grid       = element_blank(),
        panel.background = element_blank(),

        axis.text = element_blank(),

        axis.line.x = element_line(colour = "black"),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),

        legend.text = element_text(size = 14),
        legend.background    = element_rect(fill = alpha("grey", 0.7)),
        legend.key.size = unit(0.1, "in"), #change legend key size
        legend.key.height = unit(0.0001, "in"), #change legend key height
        legend.key.width = unit(0.0001, "in"), #change legend key width
        legend.title = element_text(size=14, face = "bold") #change legend title font size

  ) + 
 coord_fixed() +  guides(
    colour = guide_legend(override.aes = list(size = 4)),
    fill   = guide_legend(override.aes = list(size = 4)))
spe$type <- NULL
return(p2)

}


plot_expression2_ppt <- function(txt,spe,gene,marker="custom",point_size=1,show_title=TRUE,cap_quantile=1) {

# cap_quantile : values above this quantile are capped (winsorized) so that a few
# outlier spots do not stretch the color scale. 1 = no capping.


ix <- which(rowData(spe)$Symbol == gene)
ix_name <- rowData(spe)$Symbol[ix]
ix_name

# Ensure gene_count is always a numeric vector, not a matrix
gene_expr <- logcounts(spe)[which(rowData(spe)$Symbol==gene),]
if (is.matrix(gene_expr)) {
  stop(glue("Multiple ENSEMBL IDs found for gene '{gene}'. Please check your annotation data."))
}
legend_title <- "LogCounts"
if (cap_quantile < 1) {
  cap <- quantile(gene_expr, cap_quantile, na.rm = TRUE, names = FALSE)
  expressed <- gene_expr[!is.na(gene_expr) & gene_expr > 0]
  # Sparse gene: the quantile over all spots is 0, use expressing spots only
  # (otherwise the whole map would be flattened to 0)
  if (cap <= 0 && length(expressed) > 0) {
    cap <- quantile(expressed, cap_quantile, names = FALSE)
    legend_title <- glue("LogCounts\n(cap q{100 * cap_quantile}, expr>0)")
  } else {
    legend_title <- glue("LogCounts\n(cap q{100 * cap_quantile})")
  }
  gene_expr <- pmin(gene_expr, cap)
}
spe$gene_count <- gene_expr
print(glue("SPE colnames before clean: {paste(colnames(colData(spe)), collapse=', ')}"))

# Remove duplicate colData columns before plotting
spe <- remove_duplicate_coldata(spe)
print(glue("SPE colnames after clean: {paste(colnames(colData(spe)), collapse=', ')}"))

#p <- make_escheR(spe)
#p1 <- p |>
#   add_fill(var = "gene_count") |> 
#   add_ground(var = "clust2", stroke = 0.5) 
#p2 <- p1 + 
#   scale_fill_gradient(low = "white", high = "black")
#highlight
third.tertile <- quantile(spe$gene_count , 0.75)
mean <- quantile(spe$gene_count , 0.5)
max <- round(max(spe$gene_count)+0.5)

max.cutoff <- max - 2
q <- sequential_hcl(2, palette = "PinkYl",  rev = TRUE)
#a vector of length two containing color names for each end of the scale.
p2 <- ggspavis::plotVisium(spe, facets=NULL,annotate = "gene_count",  image =FALSE,
  legend_position = "right", pal="turbo", show_axes = TRUE,point_size = point_size) +
  xlab("") +
  ylab("") +
  guides(fill = guide_colorbar(title = legend_title)) +
  { if (show_title) ggtitle(glue("{gene} {txt} {marker}")) } +
  theme(#plot.title = element_text(size = 10),
        #legend.position = "bottom",  # or "bottom", "none"
        plot.background  = element_blank(),
        panel.grid       = element_blank(),
        # Core of image
    panel.background = element_rect(fill = "black",color="NA"),
        legend.background = element_rect(
          fill = alpha("white", 0),  # transparent
          color = NA
        ),
        legend.key.height = unit(0.5, "cm"),
        legend.key.width = unit(0.4, "cm"),
        plot.margin = margin(5, 5, 5, 5),  # top, right, bottom, left        #axis.title = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        strip.text = element_blank(), # remove title of each facet

        legend.text = element_text(size = 12),
       
        legend.title = element_text(size=12, face = "bold") #change legend title font size
   )  +
   #+ ggplot2::scale_fill_gradientn(
   #     values = scales::rescale(c(0,max.cutoff,max)),  # Controls how fast it moves through the colors
   #     colors = q ) +
    coord_fixed() 
#+ coord_equal() +  theme_void()

spe$gene_count <- NULL
# Adjust the alpha
p2$layers[[1]]$aes_params$alpha <- 1


return(p2)

}


plot_pathway_ppt <- function(x, spe, matrice, n_genes = NA, title = NULL, subtitle = NULL) {

  # Get pathway score for this signature - same pattern as plot_signature2
  ix <- which(rownames(matrice) == x)
  score <- as.data.frame(matrice[ix, ])
  colnames(score) <- "pathway_score"

  # Add to SPE - initialize with NA then fill with calculated scores
  spe$pathway_score <- NA_real_  # Initialize with NA for all spots
  spe$pathway_score <- as.numeric(unlist(score))

  # Format title - callers (e.g. one panel per sample in a patchwork) can
  # override title/subtitle instead of the default pathway name/gene count.
  title_text <- if (!is.null(title)) title else format_pathway_title(x)
  subtitle_text <- if (!is.null(subtitle)) subtitle else if (!is.na(n_genes)) glue("n = {n_genes} genes") else NULL

  # Create plot with NA handling
  p <- ggspavis::plotVisium(spe, 
    facets = NULL,
    annotate = "pathway_score",
    image = FALSE,
    legend_position = "right", 
    pal = "coolwarm", 
    show_axes = TRUE,
    point_size = 1,
    pal_reverse=TRUE) + 
  xlab("") +
  ylab("") +
  guides(fill = guide_colorbar(title = "Pathway Score")) +
  ggtitle(title_text, subtitle = subtitle_text) +
  theme(#plot.title = element_text(size = 10),
        #legend.position = "bottom",  # or "bottom", "none"
        plot.background  = element_blank(),
        panel.grid       = element_blank(),
        # Core of image
        panel.background = element_rect(fill = "black",color="NA"),
        legend.background = element_rect(
          fill = alpha("white", 0),  # transparent
          color = NA
        ),
        legend.key.height = unit(0.5, "cm"),
        legend.key.width = unit(0.4, "cm"),
        plot.margin = margin(5, 5, 5, 5),  # top, right, bottom, left        #axis.title = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        plot.subtitle = element_text(size = 9, face = "italic"),
        legend.text = element_text(size = 12),
        legend.title = element_text(size=12, face = "bold") #change legend title font size
   )  +
   #+ ggplot2::scale_fill_gradientn(
   #     values = scales::rescale(c(0,max.cutoff,max)),  # Controls how fast it moves through the colors
   #     colors = q ) +
    coord_fixed() 
  # Adjust the alpha
  p$layers[[1]]$aes_params$alpha <- 1
  spe$pathway_score <- NULL

  return(p)
}

# Turns an MSigDB gs_name (e.g. "REACTOME_TCA_CYCLE") into a wrapped, title-cased
# plot title. strip_prefixes lets callers also drop e.g. "HALLMARK_" without
# changing the default behavior used by plot_pathway_ppt (step-10b).
format_pathway_title <- function(x, width = 40, strip_prefixes = c("REACTOME_")) {
  title_text <- x
  for (p in strip_prefixes) title_text <- gsub(p, "", title_text)
  title_text <- tolower(title_text)
  title_text <- tools::toTitleCase(gsub("_", " ", title_text))
  str_wrap(title_text, width = width)
}

# Loads the MSigDB collections shared by step-10a/step-10b/step-postAnnotation-pathways*
# (C2 canonical REACTOME pathways + H hallmark gene sets), keyed by pathway_sets name.
load_pathway_gene_sets <- function(pathway_sets = c("C2-CP:REACTOME", "H")) {
  gene_sets <- list()
  if ("C2-CP:REACTOME" %in% pathway_sets) {
    gene_sets[["C2-CP:REACTOME"]] <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:REACTOME")
  }
  if ("H" %in% pathway_sets) {
    gene_sets[["H"]] <- msigdbr(species = "Homo sapiens", category = "H")
  }
  gene_sets[pathway_sets]
}

# Named list pathway_set -> named vector (gs_name -> n genes), from load_pathway_gene_sets() output.
pathway_gene_set_sizes <- function(gene_sets_list) {
  lapply(gene_sets_list, function(gene_sets) {
    lengths(split(x = gene_sets$ensembl_gene, f = gene_sets$gs_name))
  })
}

# Named list pathway_set -> list(gs_name -> ensembl ids), ready for ssgseaParam()/AUCell geneSets=.
pathway_gene_set_lists <- function(gene_sets_list) {
  lapply(gene_sets_list, function(gene_sets) {
    split(x = gene_sets$ensembl_gene, f = gene_sets$gs_name)
  })
}

# Calcule le score ssGSEA (GSVA::ssgseaParam) pour UNE combinaison de flags de
# sélection, à partir de spot_expression_combined_ALL.rds (déjà produit par
# step-postAnnotation-aggregation.R) - même logique que l'ancien
# step-postAnnotation-pathways-ssgsea.R, factorisée ici pour être appelable
# soit une fois (step-postAnnotation-pathways-ssgsea.R), soit en parallèle sur
# plusieurs patients à la fois (step-postAnnotation-pathways-ssgsea-perAllPatient.R,
# furrr::future_map, même convention "un worker par patient" que
# step-postAnnotation-pathways-moranI-perAllSample.R) - chaque patient a son
# propre sous-dossier de sortie (cosine.dir dépend de sample_mode/patient via
# file_suffix), donc les workers ne se marchent jamais dessus. Requiert que le
# caller ait déjà fait
# library(Matrix)/library(msigdbr)/library(GSVA)/library(BiocParallel)/library(data.table)/library(glue).
run_pathways_ssgsea <- function(root, output.dir.name, samples,
                                 sample_mode, patient, filter_column, filter_value, clinical_data,
                                 celltype_group, fc_cutoff, gene_list,
                                 pathway_set, num_workers) {

  sample_sel <- resolve_sample_selection(
    mode = sample_mode,
    all_samples = samples,
    patient = patient,
    filter_column = filter_column,
    filter_value = filter_value,
    clinical_data = clinical_data
  )
  file_suffix <- compute_file_suffix(sample_sel$tag, celltype_group, gene_list, fc_cutoff)

  cosine.dir <- file.path(output.dir.name, "step-postAnnotation", file_suffix, fsep="/")
  print(glue("[{file_suffix}] Output directory: {cosine.dir}"))

  combined_file <- file.path(cosine.dir, "spot_expression_combined_ALL.rds", fsep="/")
  if (!file.exists(combined_file)) {
    stop(glue("[{file_suffix}] {combined_file} not found. Run step-postAnnotation-aggregation.R with the same flags first."))
  }
  expr_all <- readRDS(combined_file)
  print(glue("[{file_suffix}] Loaded combined all-transcriptome matrix: {nrow(expr_all)} genes x {ncol(expr_all)} spots"))

  pathway_sets <- if (pathway_set == "all") c("C2-CP:REACTOME", "H") else pathway_set
  cgp_gene_sets <- load_pathway_gene_sets(pathway_sets)
  gene_set_lists <- pathway_gene_set_lists(cgp_gene_sets)

  bp <- BiocParallel::MulticoreParam(workers = num_workers)

  for (ps in pathway_sets) {
    print(glue("[{file_suffix}] === Processing pathway set: {ps} ==="))
    gene_sets <- gene_set_lists[[ps]]

    ssgseaPar <- ssgseaParam(expr_all, geneSets = gene_sets, normalize = FALSE, minSize = 5, maxSize = 300)
    ssGseaScore <- gsva(ssgseaPar, BPPARAM = bp, verbose = TRUE)
    print(glue("[{file_suffix}] ssGSEA score matrix: {nrow(ssGseaScore)} pathways x {ncol(ssGseaScore)} spots"))

    score_file <- file.path(cosine.dir, glue("step-postAnnotation-pathways-ssGseaScore-{ps}.rds"), fsep="/")
    saveRDS(ssGseaScore, file = score_file)
    print(glue("[{file_suffix}] Saved: {score_file}"))

    rm(ssgseaPar, ssGseaScore)
    gc(verbose = FALSE)
  }

  print(glue("[{file_suffix}] === ssGSEA pathway scoring complete ==="))
  invisible(file_suffix)
}

# Régénère la figure t-SNE d'UN pathway pour UN patient - utilisée par
# step-postAnnotation-patchwork-pathway-embedings-perpatient.R (un pathway
# choisi à la main, replotté patient par patient et assemblé en patchwork).
# overwrite=FALSE (défaut: TRUE) renvoie le PNG existant tel quel s'il est
# déjà là, sans rien recalculer - utile pour un appelant qui boucle sur
# beaucoup de (pathway, patient) et ne veut pas tout refaire à chaque relance.
# Retourne le chemin du PNG, ou NA_character_ si le pathway/les fichiers
# requis sont introuvables pour ce patient (jamais d'erreur - laisse
# l'appelant décider quoi faire d'un patient manquant). Requiert que le
# caller ait déjà fait library(ggplot2)/library(glue)/library(data.table)/
# library(grid)/library(msigdbr)/library(stringr).
render_pathway_patient_png <- function(patient_id, pathway, output.dir.name,
                                        celltype_group, fc_cutoff, gene_list,
                                        method = NA, candidate_sets = c("C2-CP:REACTOME", "H"),
                                        overwrite = TRUE) {
  sample_tag <- glue("patient-{patient_id}")
  file_suffix <- compute_file_suffix(sample_tag, celltype_group, gene_list, fc_cutoff)
  cosine.dir <- file.path(output.dir.name, "step-postAnnotation", file_suffix, fsep="/")
  figures.dir <- file.path(cosine.dir, "figures", fsep="/")

  # Nombre de gènes du panel utilisé pour la PCA/Harmony/t-SNE de CE patient -
  # à ne pas confondre avec la taille du gene set du pathway, n_pathway_genes
  # plus bas.
  selected_genes_file <- file.path(cosine.dir, "selected_genes.tsv", fsep="/")
  n_panel_genes <- if (file.exists(selected_genes_file)) nrow(fread(selected_genes_file, sep="\t", data.table=F)) else NA

  # ----- Méthode t-SNE (persistée par step-postAnnotation-pathways-moranI.R, sauf override) -----
  used_method <- method
  if (is.na(used_method)) {
    method_file <- file.path(cosine.dir, "step-postAnnotation-pathways-method.txt", fsep="/")
    used_method <- if (file.exists(method_file)) readLines(method_file, n = 1) else "harmony_scaled"
  }

  # ----- overwrite=FALSE : renvoie le PNG existant sans rien recharger si un
  # des pathway.set candidats a déjà produit ce fichier (nom déductible sans
  # lire les matrices ssGSEA, contrairement à la recherche de collection
  # ci-dessous) -----
  if (!overwrite) {
    for (cand in candidate_sets) {
      cand_safe <- gsub("[: ]+", "-", cand)
      candidate_path <- file.path(figures.dir, glue("{used_method}_tsne_pathway_{cand_safe}"), glue("{used_method}_tsne_pathway_{cand_safe}_{pathway}.png"), fsep="/")
      if (file.exists(candidate_path)) {
        return(candidate_path)
      }
    }
  }

  # ----- Trouver la collection qui contient ce pathway -----
  pathway.set <- NULL
  ssGseaScore <- NULL
  for (cand in candidate_sets) {
    score_file <- file.path(cosine.dir, glue("step-postAnnotation-pathways-ssGseaScore-{cand}.rds"), fsep="/")
    if (!file.exists(score_file)) next
    score_mat <- readRDS(score_file)
    if (pathway %in% rownames(score_mat)) {
      pathway.set <- cand
      ssGseaScore <- score_mat
      break
    }
    rm(score_mat)
  }
  if (is.null(pathway.set)) {
    warning(glue("[{patient_id}] pathway '{pathway}' not found in any ssGSEA score matrix - skipped (run step-postAnnotation-pathways-ssgsea.R first?)"))
    return(NA_character_)
  }
  pathway_set_safe <- gsub("[: ]+", "-", pathway.set)
  pathway_set_dir <- file.path(figures.dir, glue("{used_method}_tsne_pathway_{pathway_set_safe}"), fsep="/")

  moranI_file <- file.path(cosine.dir, glue("step-postAnnotation-pathways-moranI-{pathway.set}.rds"), fsep="/")
  tsne_file <- file.path(cosine.dir, glue("pca_tsne_coords_{used_method}.tsv"), fsep="/")
  if (!file.exists(moranI_file) || !file.exists(tsne_file)) {
    warning(glue("[{patient_id}] {moranI_file} or {tsne_file} not found - skipped"))
    return(NA_character_)
  }
  moranI <- readRDS(moranI_file)
  if (!pathway %in% rownames(moranI)) {
    warning(glue("[{patient_id}] pathway '{pathway}' not found in {moranI_file} - skipped"))
    return(NA_character_)
  }
  observed <- moranI[pathway, "observed"]

  tsne_coords <- fread(tsne_file, sep="\t", data.table=F)
  rownames(tsne_coords) <- tsne_coords$spot_id
  common_spots <- intersect(colnames(ssGseaScore), rownames(tsne_coords))
  if (length(common_spots) == 0) {
    warning(glue("[{patient_id}] no common spots between ssGSEA score matrix and t-SNE coordinates - skipped"))
    return(NA_character_)
  }
  n_spots <- length(common_spots)

  cgp_gene_sets <- load_pathway_gene_sets(pathway.set)
  n_pathway_genes <- unname(pathway_gene_set_sizes(cgp_gene_sets)[[pathway.set]][pathway])

  df <- tsne_coords[common_spots, c("spot_id", "TSNE1", "TSNE2")]
  df$pathway_score <- as.numeric(ssGseaScore[pathway, common_spots])

  title_text <- format_pathway_title(pathway, strip_prefixes = c("REACTOME_", "HALLMARK_"))
  subtitle_text <- glue("n = {n_pathway_genes} pathway genes | Moran's I = {round(observed, 3)} | {patient_id} | {n_panel_genes} panel genes, {n_spots} spots")

  p <- plot_pathway_embedding(df, title = title_text, subtitle = subtitle_text)

  if (!dir.exists(pathway_set_dir)) dir.create(pathway_set_dir, recursive = TRUE)
  fname <- glue("{used_method}_tsne_pathway_{pathway_set_safe}_{pathway}.png")
  fpath <- file.path(pathway_set_dir, fname, fsep="/")
  ggsave(fpath, p, width = 6, height = 5, dpi = 300)
  print(glue("[{patient_id}] saved: {fpath}"))
  fpath
}

# Calcule le Moran's I (MERINGUE) dans l'espace t-SNE pour UNE combinaison de
# flags de sélection, à partir des scores ssGSEA déjà calculés par
# step-postAnnotation-pathways-ssgsea.R (aucun ssGSEA recalculé ici) - même
# logique que l'ancien step-postAnnotation-pathways.R, juste la moitié
# Moran's I. Factorisée ici pour être appelable soit une fois
# (step-postAnnotation-pathways-moranI.R), soit en parallèle sur plusieurs
# patients à la fois (step-postAnnotation-pathways-moranI-perAllSample.R,
# furrr::future_map, même convention "un worker par patient" que
# step-postAnnotation-aggregation.R) - chaque patient a son propre
# sous-dossier de sortie (cosine.dir dépend de sample_mode/patient via
# file_suffix), donc les workers ne se marchent jamais dessus. Requiert que
# le caller ait déjà fait library(MERINGUE)/library(data.table)/library(glue).
run_pathways_moranI <- function(root, output.dir.name, samples,
                                 sample_mode, patient, filter_column, filter_value, clinical_data,
                                 celltype_group, fc_cutoff, gene_list,
                                 method, pathway_set, max_spots_moranI, moranI_seed) {

  sample_sel <- resolve_sample_selection(
    mode = sample_mode,
    all_samples = samples,
    patient = patient,
    filter_column = filter_column,
    filter_value = filter_value,
    clinical_data = clinical_data
  )
  file_suffix <- compute_file_suffix(sample_sel$tag, celltype_group, gene_list, fc_cutoff)

  cosine.dir <- file.path(output.dir.name, "step-postAnnotation", file_suffix, fsep="/")
  print(glue("[{file_suffix}] Output directory: {cosine.dir}"))

  pathway_sets <- if (pathway_set == "all") c("C2-CP:REACTOME", "H") else pathway_set

  load_score <- function(ps) {
    f <- file.path(cosine.dir, glue("step-postAnnotation-pathways-ssGseaScore-{ps}.rds"), fsep="/")
    if (!file.exists(f)) stop(glue("{f} not found. Run step-postAnnotation-pathways-ssgsea.R with the same flags first."))
    readRDS(f)
  }
  scores <- setNames(lapply(pathway_sets, load_score), pathway_sets)

  # ----- Coordonnées t-SNE (localisation spatiale pour le Moran's I) -----
  used_method <- method
  tsne_file <- file.path(cosine.dir, glue("pca_tsne_coords_{used_method}.tsv"), fsep="/")
  if (!file.exists(tsne_file) && used_method == "harmony_scaled") {
    print(glue("[{file_suffix}] {tsne_file} not found (single sample_id - Harmony skipped?) - falling back to raw_scaled t-SNE."))
    used_method <- "raw_scaled"
    tsne_file <- file.path(cosine.dir, glue("pca_tsne_coords_{used_method}.tsv"), fsep="/")
  }
  if (!file.exists(tsne_file)) {
    stop(glue("{tsne_file} not found. Run step-postAnnotation-embeddings.R with the same flags first."))
  }
  tsne_coords <- fread(tsne_file, sep="\t", data.table=F)
  print(glue("[{file_suffix}] Loaded {nrow(tsne_coords)} t-SNE coordinates ({used_method}) from: {tsne_file}"))
  rownames(tsne_coords) <- tsne_coords$spot_id

  # Tous les pathway sets sont scorés sur le même univers de spots (même
  # spot_expression_combined_ALL.rds en amont) - un seul alignement/
  # sous-échantillonnage, réutilisé pour chaque pathway.set.
  common_spots <- intersect(colnames(scores[[1]]), tsne_coords$spot_id)
  if (length(common_spots) == 0) stop(glue("[{file_suffix}] No common spots between the ssGSEA score matrix and the t-SNE coordinates."))
  if (length(common_spots) < ncol(scores[[1]])) {
    print(glue("[{file_suffix}] {ncol(scores[[1]]) - length(common_spots)} spot(s) dropped (missing t-SNE coordinates)."))
  }
  pos <- as.matrix(tsne_coords[common_spots, c("TSNE1", "TSNE2")])

  # ----- Sous-échantillonnage des spots pour le Moran's I (nombre égal par sample_id) -----
  if (length(common_spots) > max_spots_moranI) {
    set.seed(moranI_seed)
    strata <- tsne_coords[common_spots, "sample_id"]
    spots_by_sample <- split(common_spots, strata)
    n_per_sample <- max(1, floor(max_spots_moranI / length(spots_by_sample)))
    moranI_spots <- unlist(lapply(spots_by_sample, function(ids) {
      sample(ids, min(n_per_sample, length(ids)))
    }), use.names = FALSE)
    print(glue("[{file_suffix}] Moran's I: {length(moranI_spots)}/{length(common_spots)} spots kept ({n_per_sample} per sample_id x {length(spots_by_sample)} samples, seed={moranI_seed}, cap={max_spots_moranI})."))
  } else {
    moranI_spots <- common_spots
    print(glue("[{file_suffix}] Moran's I: using all {length(moranI_spots)} spots (below the {max_spots_moranI} cap)."))
  }
  write.table(data.frame(spot_id = moranI_spots), file.path(cosine.dir, "step-postAnnotation-pathways-moranI-spots-used.tsv", fsep="/"),
              row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)

  # ----- Voisinage spatial dans l'espace t-SNE (une fois, partagé par tous les pathway sets) -----
  print(glue("[{file_suffix}] Building t-SNE spatial neighbor graph (MERINGUE)..."))
  pos_moranI <- pos[moranI_spots, , drop = FALSE]
  d <- dist(pos_moranI)
  n <- 3 # increase to remove edges of the network - même heuristique que step-10a.R
  value <- unname(summary(d)[2]) / n
  w <- MERINGUE::getSpatialNeighbors(pos_moranI, filterDist = value)
  rm(d)

  # ----- Moran's I, pathway set par pathway set -----
  for (ps in pathway_sets) {
    print(glue("[{file_suffix}] === Processing pathway set: {ps} ==="))
    ssGseaScore <- scores[[ps]]

    I <- MERINGUE::getSpatialPatterns(ssGseaScore[, moranI_spots, drop = FALSE], w, verbose = FALSE)
    I <- I[order(I$observed, decreasing = TRUE), ]

    moranI_rds_file <- file.path(cosine.dir, glue("step-postAnnotation-pathways-moranI-{ps}.rds"), fsep="/")
    moranI_tsv_file <- file.path(cosine.dir, glue("step-postAnnotation-pathways-moranI-{ps}.tsv"), fsep="/")

    saveRDS(I, file = moranI_rds_file)
    write.table(I, moranI_tsv_file, row.names = TRUE, col.names = NA, sep = "\t", quote = FALSE)

    print(glue("[{file_suffix}] Saved: {moranI_rds_file} / {moranI_tsv_file}"))
  }

  # Persisté pour que step-postAnnotation-embeddings-plot-pathways.R et
  # step-postAnnotation-pathways-pdf.R n'aient pas à re-deviner/re-fallback
  # entre raw_scaled et harmony_scaled.
  writeLines(used_method, file.path(cosine.dir, "step-postAnnotation-pathways-method.txt", fsep="/"))

  print(glue("[{file_suffix}] === Moran's I (t-SNE) complete ==="))
  invisible(file_suffix)
}

# Pathway pendant de step-3.R (getTopHVGs sur des gènes) : reprend les scores
# ssGSEA déjà calculés par step-postAnnotation-pathways-ssgsea.R (AUCUN ssGSEA
# recalculé ici) et applique scran::modelGeneVar()/getTopHVGs() sur la matrice
# pathways x spots (pathways en lignes, comme des "gènes") pour ressortir les
# pathways les plus variables (variance au-dessus de la tendance moyenne/
# variance ajustée sur l'ensemble des pathways) plutôt que les gènes les plus
# variables. Parmi ce top --prop (ex: 10%), un pathway n'est gardé dans le tsv
# "tophvg" final que si son score ssGSEA change de signe entre le 1er et le
# 3ème tertile (même critère "sign_flip" que
# step-postAnnotation-pathways-moranI-export.R, mais calculé seulement sur ce
# sous-ensemble déjà réduit, pas sur tous les pathways). Requiert que le
# caller ait déjà fait library(scran)/library(glue)/library(ggplot2) (pour le
# plot diagnostic mean/variance, même logique que step-3.R).
run_pathways_hvg <- function(root, output.dir.name, samples,
                              sample_mode, patient, filter_column, filter_value, clinical_data,
                              celltype_group, fc_cutoff, gene_list,
                              pathway_set, prop, top_n_label = 20) {

  sample_sel <- resolve_sample_selection(
    mode = sample_mode,
    all_samples = samples,
    patient = patient,
    filter_column = filter_column,
    filter_value = filter_value,
    clinical_data = clinical_data
  )
  file_suffix <- compute_file_suffix(sample_sel$tag, celltype_group, gene_list, fc_cutoff)

  cosine.dir <- file.path(output.dir.name, "step-postAnnotation", file_suffix, fsep="/")
  figures.dir <- file.path(cosine.dir, "figures", fsep="/")
  if (!dir.exists(figures.dir)) dir.create(figures.dir, recursive = TRUE)
  print(glue("[{file_suffix}] Output directory: {cosine.dir}"))

  pathway_sets <- if (pathway_set == "all") c("C2-CP:REACTOME", "H") else pathway_set

  for (ps in pathway_sets) {
    print(glue("[{file_suffix}] === Processing pathway set: {ps} ==="))

    score_file <- file.path(cosine.dir, glue("step-postAnnotation-pathways-ssGseaScore-{ps}.rds"), fsep="/")
    if (!file.exists(score_file)) {
      stop(glue("[{file_suffix}] {score_file} not found. Run step-postAnnotation-pathways-ssgsea.R with the same flags first."))
    }
    ssGseaScore <- readRDS(score_file)
    print(glue("[{file_suffix}] Loaded ssGSEA score matrix: {nrow(ssGseaScore)} pathways x {ncol(ssGseaScore)} spots"))

    # Les scores ssGSEA (normalize=FALSE) sont signés et centrés près de 0,
    # contrairement aux logcounts (toujours >= 0) attendus par step-3.R. Le
    # modèle paramétrique de fitTrendVar() élève la moyenne à une puissance
    # non-entière (m^(1+exp(N))) : une moyenne négative y donne NaN, donc tout
    # pathway "sous-exprimé en moyenne" se ferait exclure silencieusement du
    # classement HVG. La variance étant invariante par translation, on décale
    # toute la matrice au-dessus de 0 avant modelGeneVar() (ne change ni la
    # variance ni le classement, juste l'axe des moyennes).
    shift <- abs(min(ssGseaScore, na.rm = TRUE)) + 1
    stats <- scran::modelGeneVar(ssGseaScore + shift)
    fit <- metadata(stats)

    all_hvps <- scran::getTopHVGs(stats, prop = 1) # tous les pathways au-dessus de la tendance ajustée
    top_hvps <- scran::getTopHVGs(stats, prop = prop)
    print(glue("[{file_suffix}] [{ps}] {length(top_hvps)}/{length(all_hvps)} highly variable pathways kept (prop={prop})"))

    stats_df <- as.data.frame(stats)
    stats_df$pathway <- rownames(stats_df)
    stats_df <- stats_df[order(stats_df$bio, decreasing = TRUE), c("pathway", setdiff(colnames(stats_df), "pathway"))]

    hvg_rds_file <- file.path(cosine.dir, glue("step-postAnnotation-pathways-hvg-{ps}.rds"), fsep="/")
    hvg_stats_file <- file.path(cosine.dir, glue("step-postAnnotation-pathways-hvg-{ps}.tsv"), fsep="/")
    top_hvg_file <- file.path(cosine.dir, glue("step-postAnnotation-pathways-tophvg-{ps}_{prop}.tsv"), fsep="/")

    saveRDS(stats, file = hvg_rds_file)
    write.table(stats_df, hvg_stats_file, row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)

    # ----- Diff tertile ssGSEA / sign flip sur les top HVP (même logique que
    # step-postAnnotation-pathways-moranI-export.R, mais restreinte au
    # sous-ensemble déjà retenu par --prop, pas tous les pathways) : moyenne
    # du 1er et du 3ème tertile de score ssGSEA (sur les scores bruts, non
    # décalés) pour chaque top HVP, différentiel tertile3-tertile1, et on ne
    # garde que les pathways où le signe change entre les deux tertiles. -----
    tertile_1_means <- numeric(length(top_hvps))
    tertile_3_means <- numeric(length(top_hvps))
    for (i in seq_along(top_hvps)) {
      scores <- as.numeric(ssGseaScore[top_hvps[i], ])
      tertile_breaks <- quantile(scores, probs = c(0, 1/3, 2/3, 1), na.rm = TRUE)
      tertile_groups <- cut(scores, breaks = tertile_breaks, labels = c("1", "2", "3"), include.lowest = TRUE)
      tertile_1_means[i] <- mean(scores[tertile_groups == "1"], na.rm = TRUE)
      tertile_3_means[i] <- mean(scores[tertile_groups == "3"], na.rm = TRUE)
    }

    top_hvg_df <- data.frame(
      pathway = top_hvps,
      ssGSEA_tertile_1_mean = tertile_1_means,
      ssGSEA_tertile_3_mean = tertile_3_means,
      ssGSEA_tertile_3_minus_1 = tertile_3_means - tertile_1_means,
      ssGSEA_sign_flip = ifelse(sign(tertile_1_means) != sign(tertile_3_means), "yes", "no")
    )
    n_before_sign_flip <- nrow(top_hvg_df)
    top_hvg_df <- top_hvg_df[top_hvg_df$ssGSEA_sign_flip == "yes", ]
    print(glue("[{file_suffix}] [{ps}] {nrow(top_hvg_df)}/{n_before_sign_flip} top HVP kept after ssGSEA tertile sign-flip filter (tertile 1 vs tertile 3)"))

    write.table(top_hvg_df, top_hvg_file, row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)

    print(glue("[{file_suffix}] Saved: {hvg_rds_file} / {hvg_stats_file} / {top_hvg_file}"))

    # ----- Plot diagnostic mean/variance (même esprit que step-3.R) -----
    # mean ramené à l'échelle ssGSEA d'origine (retrait du shift) pour rester
    # interprétable ; fit$trend() attend en revanche des valeurs décalées.
    df <- data.frame(mean = fit$mean - shift, var = fit$var, pathway = rownames(stats))
    df$in_top_hvps <- df$pathway %in% top_hvg_df$pathway
    top_label <- head(stats_df$pathway, top_n_label)
    df$label <- ifelse(df$pathway %in% top_label, df$pathway, "")

    p <- ggplot(df, aes(x = mean, y = var, color = in_top_hvps)) +
      geom_point(alpha = 0.6) +
      stat_function(fun = function(x) fit$trend(x + shift), colour = "dodgerblue", linewidth = 1, inherit.aes = FALSE) +
      scale_color_manual(values = c(`TRUE` = "firebrick", `FALSE` = "gray50"), name = glue("top {prop*100}% HVP\n(sign flip)")) +
      ggrepel::geom_text_repel(aes(label = label), size = 2.5, max.overlaps = Inf, show.legend = FALSE) +
      labs(x = "mean ssGSEA score", y = "variance", title = glue("Highly variable pathways - {ps}"), subtitle = file_suffix) +
      theme_minimal()

    plot_file <- file.path(figures.dir, glue("step-postAnnotation-pathways-hvg-{ps}.png"), fsep="/")
    ggsave(plot_file, plot = p, width = 8, height = 6, dpi = 150)
    print(glue("[{file_suffix}] Saved plot: {plot_file}"))
  }

  print(glue("[{file_suffix}] === Highly variable pathways complete ==="))
  invisible(file_suffix)
}

# Embedding scatter (t-SNE/PCA) colored by a continuous pathway score - same
# visual language as make_expr_scatter() in step-postAnnotation-embeddings-plot-expression.R,
# but diverging (score centered on 0, as ssGSEA scores are) instead of sequential.
plot_pathway_embedding <- function(df, score_col = "pathway_score", x_col = "TSNE1", y_col = "TSNE2",
                                    title = NULL, subtitle = NULL, point_size = 0.6) {
  df <- df[order(abs(df[[score_col]])), ]  # plot most extreme scores last (on top)
  max_abs <- max(abs(df[[score_col]]), na.rm = TRUE)

  ggplot(df, aes(x = .data[[x_col]], y = .data[[y_col]], color = .data[[score_col]])) +
    geom_point(size = point_size, alpha = 0.85) +
    scale_color_gradient2(
      low = "#2166AC", mid = "grey90", high = "#B2182B", midpoint = 0,
      limits = c(-max_abs, max_abs), name = "ssGSEA\nscore"
    ) +
    labs(title = title, subtitle = subtitle, x = "", y = "") +
    theme_minimal(base_size = 10) +
    theme(
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank(),
      plot.subtitle = element_text(size = 9, face = "italic")
    ) +
    coord_fixed()
}

plot_expression2 <- function(txt,spe,gene,highlight=NULL) {

print(glue("SPE colnames before clean: {paste(colnames(colData(spe)), collapse=', ')}"))

ix <- which(rowData(spe)$Symbol == gene)
ix_name <- rowData(spe)$Symbol[ix]
ix_name

# Ensure gene_count is always a numeric vector, not a matrix
gene_expr <- logcounts(spe)[which(rowData(spe)$Symbol==gene),]
if (is.matrix(gene_expr)) {
  stop(glue("Multiple ENSEMBL IDs found for gene '{gene}'. Please check your annotation data."))
}
spe$gene_count <- gene_expr

# Remove duplicate colData columns before plotting
spe <- remove_duplicate_coldata(spe)
print(glue("SPE colnames after clean: {paste(colnames(colData(spe)), collapse=', ')}"))

#p <- make_escheR(spe)
#p1 <- p |>
#   add_fill(var = "gene_count") |> 
#   add_ground(var = "clust2", stroke = 0.5) 
#p2 <- p1 + 
#   scale_fill_gradient(low = "white", high = "black")
#highlight
third.tertile <- quantile(spe$gene_count , 0.75)
mean <- quantile(spe$gene_count , 0.5)
max <- round(max(spe$gene_count)+0.5)

print(mean)
print(third.tertile)
print(max)

print(mean)
print(third.tertile)
print(max)

max.cutoff <- max - 2
q <- sequential_hcl(2, palette = "PinkYl",  rev = TRUE)
#a vector of length two containing color names for each end of the scale.
p2 <- ggspavis::plotVisium(spe, 
  facets=NULL,
  annotate = "gene_count",
  image =FALSE,
  legend_position = "right", 
  pal=q,
  show_axes = TRUE,
  point_size = 1.25,
  highlight=highlight) + 
  xlab("") +
  ylab("") +
  guides(fill = guide_colorbar(title = "LogCounts")) + 
  ggtitle(glue("{gene} {txt}")) + 
  theme(#plot.title = element_text(size = 10), 
        #legend.position = "bottom",  # or "bottom", "none"
        legend.key.height = unit(1, "cm"),
        legend.key.width = unit(0.4, "cm"),
        plot.margin = margin(5, 5, 5, 5),  # top, right, bottom, left        #axis.title = element_blank(), 
        axis.text = element_blank()
        #axis.ticks = element_blank()
   )  + ggplot2::scale_fill_gradientn(
        #limits = c(0, 10),
        values = scales::rescale(c(0,max.cutoff,max)),  # Controls how fast it moves through the colors
        #name = "Value"
        #breaks = c(0, 2, 4, 6, 8),
        #limits = c(0, 1),  # Adjust to your actual data range
        colors = q ) +
    coord_fixed() 
#+ coord_equal() +  theme_void()

spe$gene_count <- NULL


return(p2)

}

testCorrelation <- function(spe,gene_of_interest,ratio=0.10,top=20) {

    gvec <- logcounts(spe)[which(rowData(spe)$Symbol==gene_of_interest),]
    #logcounts(spe)[which(rowData(spe)$Symbol==gene),]
    n_top <- round(length(gvec) * ratio)
    top_spots <- order(gvec, decreasing = TRUE)[1:n_top]
    # Subset expression matrix for those spots
    expr_top <- logcounts(spe)[, top_spots]

    # Compute correlation between the gene of interest and all other genes
    cors <- apply(expr_top, 1, function(x) cor(x, gvec[top_spots], method = "pearson", use = "pairwise.complete.obs"))
    # Sort correlations
    cors_sorted <- sort(cors, decreasing = TRUE)

    # Show top correlated genes (excluding self-correlation)
    test <- cors_sorted[1:top]
    sym <- rowData(spe)$Symbol
    names(sym) <- rownames(spe)

    vec <- unname(sym[names(test)])              # e.g. "TP53"

return(vec)
}


scMultipleDot <- function(
    spe,
    markers_ENSEMBL,
    group_var = "celltype",
    condition_var = "condition",
    color_gradient = c("blue", "yellow"),
    size_range = c(4, 15),
    standardize = FALSE,
    scale_range = c(-2.5, 2.5)
) {
  
  if (!all(c(group_var, condition_var) %in% colnames(colData(spe)))) {
    stop(glue("group_var '{group_var}' or condition_var '{condition_var}' not found in colData(spe)."))
  }

  expression_matrix <- as.matrix(logcounts(spe))
  expression_matrix <- expression_matrix[unname(markers_ENSEMBL),]
  rownames(expression_matrix) <- genes[unname(markers_ENSEMBL),2]

  group_info     <- as.character(colData(spe)[[group_var]])
  condition_info <- as.character(colData(spe)[[condition_var]])

  group_levels     <- unique(group_info)
  condition_levels <- unique(condition_info)

  dot_data <- data.frame(
    gene = character(),
    group = character(),
    condition = character(),
    avg_exp_raw = numeric(),
    pct_exp = numeric()
  )


  for (gene in names(markers_ENSEMBL)) {

    if (!(gene %in% rownames(expression_matrix))) {
      print(paste("Gene not found:", gene))
      next
    }

    gene_exp <- expression_matrix[gene, ]

    for (g in group_levels) {
      for (c in condition_levels) {

        cells <- which(group_info == g & condition_info == c)

        if (length(cells) == 0) next

        avg_exp <- mean(gene_exp[cells], na.rm = TRUE)
        pct_exp <- mean(gene_exp[cells] > 0, na.rm = TRUE) * 100

        dot_data <- rbind(dot_data, data.frame(
          gene = gene,
          group = g,
          condition = c,
          avg_exp_raw = avg_exp,
          pct_exp = pct_exp
        ))
      }
    }
  }


  if (nrow(dot_data) == 0) {
    stop("dot_data is empty, check if genes exist in the expression matrix.")
  }


  if (standardize) {

    dot_data <- dot_data %>%
      group_by(gene) %>%
      mutate(

        #avg_exp_scaled = scale(log1p(avg_exp_raw)),
       avg_exp_scaled = scale(log1p(avg_exp_raw)),

        avg_exp_scaled = scales::rescale(
          avg_exp_scaled,
          to = scale_range,
          from = c(min(avg_exp_scaled), max(avg_exp_scaled))
        )
      ) %>%
      ungroup()
  } else {

    dot_data$avg_exp_scaled <- dot_data$avg_exp_raw
  }


  dot_data$gene <- factor(dot_data$gene, levels = markers)
  dot_data$group <- factor(dot_data$group, levels = group_levels)


  p <- ggplot(dot_data, aes(
    x = condition,
    y = gene,
    size = pct_exp,
    fill = avg_exp_scaled
  )) +
    geom_point(shape = 21, color = "black") +
    scale_size_continuous(range = size_range) +
    scale_fill_gradientn(colors = color_gradient) +
    scale_y_discrete(limits = markers) +
    facet_grid(cols = vars(group), scales = "fixed", space = "free") +
    theme_bw() +
    theme(
      strip.background = element_rect(fill = "white"),
      strip.text = element_text(size = 20, face = "bold"),
      axis.title.x = element_blank(),
      axis.title.y = element_blank(),
      axis.text.x = element_text(size = 20, color = "black", angle = 45, hjust = 1),
      axis.text.y = element_text(size = 20, color = "black"),
      axis.ticks.x = element_blank(),
      axis.ticks.y = element_blank(),
      legend.text = element_text(size = 18),
      legend.title = element_text(size = 18)
    ) +
    labs(
      x = "",
      y = "",
      fill = ifelse(standardize, "Scaled Expression", "Expression"),
      size = "Fraction of cells (%)"
    )

  return(p)
}

scDot <- function(spe, markers, group_var = "celltype", 
                  color = c("#FFFFCC","#C7E9B4","#7FCDBB","#41B6C4","#1D91C0"),
                  scale_range = c(-1, 1)) {

  expression_matrix <- as.matrix(logcounts(spe))
  expression_matrix <- expression_matrix[unname(markers_ENSEMBL),]
  rownames(expression_matrix) <- genes[unname(markers_ENSEMBL),2]


  celltypes     <- as.character(colData(spe)[[group_var]])


  dot_data <- data.frame(
    gene = character(),
    celltype = character(),
    avg_exp_raw = numeric(),
    pct_exp = numeric()
  )

  for (gene in rownames(expression_matrix)) {

    gene_exp <- as.numeric(expression_matrix[gene, ])

    for (celltype in unique(celltypes)) {

      cell_indices <- celltypes == celltype

      avg_exp_raw <- mean(gene_exp[cell_indices])
    
      pct_exp <- mean(gene_exp[cell_indices] > 0) * 100

      dot_data <- rbind(dot_data, data.frame(
        gene = gene,
        celltype = celltype,
        avg_exp_raw = avg_exp_raw,
        pct_exp = pct_exp
      ))
    }
  }

  dot_data$avg_exp_scaled <- dot_data$avg_exp_raw
  
  #dot_data$gene <- factor(dot_data$gene, levels = rev(genes[unname(markers_ENSEMBL),2]))

  ggplot(dot_data, aes(x = celltype, y = gene, size = pct_exp, fill = avg_exp_scaled)) +
    geom_point(shape = 21,
               color = "black",
               stroke = 0.5) +
    scale_fill_gradientn(colors = color) +
    scale_size_continuous(range = c(1, 8)) +
    coord_flip() +
    theme_bw() +
    theme(
      axis.title.x = element_blank(),
      axis.title.y = element_blank(),
      axis.text.x = element_text(size = 9, color = "black", angle = 45, hjust = 1),
      axis.ticks.x = element_blank(),
      axis.text.y = element_text(size = 9, color = "black"),
      axis.ticks.y = element_blank(),
      legend.text = element_text(size = 15),
      legend.title = element_text(size = 9)
    ) +
    labs(
      x = "Cell Type",
      y = "Gene",
      size = "Fraction of cells (%)",
      fill = "Expression"
    )
}