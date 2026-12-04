# by: Floriane Coulmance: 05/11/2025
#
# PURPOSE
#   This file contains reusable functions for data preparation,
#   statistical analyses and visualisation.
#
#   Source this file before running the main analysis scripts.
#   It contains function definitions only and does not execute
#   the analyses automatically.
#
# USAGE
#   source("../scripts/R/helper_functions.R")
#___________________________________________________________________


# ============================================================
# FUNCTION: get_arg()
# ============================================================
# Description:
#   Retrieve the value associated with a command-line argument.
#
# Arguments:
#   flag:
#     Name of the command-line argument to retrieve
#     (e.g. "--input").
#
#   default:
#     Value returned if the argument is not found.
#     Defaults to NULL.
#
# Requirements:
#   The function expects an object called 'args' containing
#   the command-line arguments, usually created using:
#   args <- commandArgs(trailingOnly = TRUE)
#
# Returns:
#   The value immediately following the specified argument,
#   or the default value if the argument is not found.
# ============================================================
get_arg <- function(flag, default = NULL) {
  
  # Find the position of the requested argument.
  idx <- which(args == flag)

  # Return the value following the flag, if available.
  if (length(idx) > 0 && length(args) > idx) {
    return(args[idx + 1])
  } else {
    return(default)
  }
}


# ============================================================
# Function to extract legend from a plot
# ============================================================
# exc_legend <- function(pca_file, species_col, num_row = 2) {
#   # create a list of species logo to integrate to plots
#   new_spec <- species_col %>%
#     mutate(
#       spec = spec,
#       html = glue(
#         "<img src='{link}' width='110' /><br>*H. {Species}*"
#       )
#     )
  
#   logos_spec <- setNames(new_spec$html, new_spec$spec)
#   # Inspect the result
#   # print(logos_spec)

#   spec_colors <- setNames(species_col$Color, species_col$spec)
#   # print(spec_colors)

#   # PC1 vs. PC2
#   p1 <- ggplot(pca_file,aes(x=PC1,y=PC2,color=spec)) + geom_point(size = 15, alpha = 0.5) 
#   p1 <- p1 + scale_color_manual(values=spec_colors, labels = logos_spec) +
#     scale_x_continuous(position = "bottom") +
#     theme(legend.position="bottom",legend.title=element_blank(),legend.box = "horizontal",legend.text =  element_markdown(size = 20),
#           panel.background = element_blank(), panel.border = element_rect(colour = "black", fill=NA, size=0.9),
#           text = element_text(size=40), legend.key=element_blank()) +
#     guides(color = guide_legend(nrow = num_row))
  
  
#   legend <- get_legend(p1)

# }


# ============================================================
# FUNCTION: add_species_logos()
# ============================================================
# Description:
#   Read a species colour table and add the corresponding
#   file paths to species logo images.
#
# Arguments:
#   color_file:
#     Path to the species metadata table.
#     The table must contain a 'Species' column.
#
#   logos_p:
#     Directory containing the species logo images.
#     Files must follow the naming convention:
#     H_<species>.l.cairo.png
#
# Returns:
#   A data frame containing the original species information
#   and an additional 'link' column with the logo file paths.
# ============================================================
add_species_logos <- function(color_file, logos_p) {
 
 # Read the species colour and metadata table.
  species_info <- read.delim(color_file, stringsAsFactors = FALSE)
  
  # Standardise species names for consistent file naming.
  species_info$Species <- tolower(trimws(species_info$Species))
  
  # Build the path to each species logo.
  species_info$link <- file.path(logos_p, paste0("H_", species_info$Species, ".l.cairo.png"))
  
  return(species_info)
}


# ============================================================
# FUNCTION: write_metadata_gxp()
# ============================================================
# Description:
#   Extract sample metadata from image filenames.
#
# Arguments:
#   PCs:
#     Data frame containing PCA results.
#     Must include an 'images' column with the original image
#     filenames.
#
# Returns:
#   The input data frame with additional metadata columns:
#     sample: sample identifier extracted from the filename.
#     geo:    three-letter geographical location code.
#     spec:   three-letter species code.
#     pop:    six-character population identifier.
#     im:     image identifier without the final four characters.
#
# Notes:
#   The function assumes that sample and population identifiers
#   follow a consistent naming convention.
# ============================================================
write_metadata_gxp <- function(PCs) {
  
  # Extract the sample identifier by removing everything
  # after the first hyphen in the image filename.
  PCs$sample <- gsub("\\-.*", "", PCs$images)
  
  # Extract metadata codes from the sample identifier.
  PCs$geo  <- stringr::str_sub(PCs$sample, -3, -1)
  PCs$spec <- stringr::str_sub(PCs$sample, -6, -4)
  PCs$pop  <- stringr::str_sub(PCs$sample, -6, -1)
  
  # Create an image identifier by removing the final four
  # characters from the original image filename.
  PCs$im   <- gsub('.{4}$', '', PCs$images)

  # Remove the unused column if it is present.
  PCs$X <- NULL
  
  return(PCs)
  
}


# ============================================================
# FUNCTION: legend_plot()
# ============================================================
# Description:
#   Create a custom species legend showing species colours,
#   logos and italicised species names.
#
# Arguments:
#   info_table:
#     Data frame containing species information.
#     Required columns:
#       spec    = species code.
#       Species = species name.
#       Color   = colour assigned to the species.
#       link    = path to the species logo.
#
#   gen:
#     Logical value controlling which species are displayed.
#     FALSE: display the standard species selection.
#     TRUE:  display the general species selection.
#
# Returns:
#   A ggplot object containing the custom species legend.
#
# Notes:
#   The number of columns and the spacing between legend
#   elements can be adjusted within the function.
# ============================================================
legend_plot <- function(info_table, gen = FALSE) {
  
  # Select the species to display.
  if (gen) {
    selected_specs <- c("atl", "cas", "eco", "esp", "flo", "gem", "lib")
  } else {
    selected_specs <- c("aff", "eco", "esp", "lib", "ran")
  }

  # Retain only the selected species.
  legend_info <- info_table %>%
    dplyr::filter(!(spec %in% selected_specs))

  # Associate each species code with its colour.
  color_map <- setNames(legend_info$Color, legend_info$spec)

  # Define the legend layout.
  n_cols <- ceiling(nrow(legend_info)/2)
  n_rows <- 2

  # Calculate the position of each species in the legend.
  legend_df <- legend_info %>%
    mutate(idx = row_number(),
          row = n_rows - ((idx - 1) %/% n_cols + 1),   # vertical position
          col = ((idx - 1) %% n_cols) * 0.4,           # horizontal position
          y_dot = row,                                 # adjust vertical dot position
          y_logo = row,                                # logo y
          y_text = row - 0.3)                          # text y

  # Build the legend:
  #   1. Add a coloured dot for each species.
  #   2. Add the corresponding species logo.
  #   3. Add the italicised species name.
  legend_plot <- ggplot(legend_df) +
  geom_point(aes(x = col - 0.2, y = y_dot, color = spec), size = 10, show.legend = FALSE) +
  scale_color_manual(values = color_map) +
  geom_image(aes(x = col, y = y_logo, image = link), size = 0.6, asp = 1.1) +
  geom_text(aes(x = col - 0.1, y = y_text, label = paste0("H. ", Species)), size = 6, vjust = 1, fontface = "italic") +
  theme_void() +
  theme(plot.margin = margin(0.3,0,5,0)) +
  coord_cartesian(clip = "off")

  return(legend_plot)

}


# ============================================================
# FUNCTION: legend_geo()
# ============================================================
# Description:
#   Create a custom geographical legend showing the colours
#   and names assigned to sampling locations.
#
# Arguments:
#   info_table:
#     Data frame containing geographical information.
#     Required columns:
#       geo       = three-letter location code.
#       Locations = full location name.
#       Color     = colour assigned to the location.
#
#   gen:
#     Logical value controlling which locations are displayed.
#     FALSE: display the standard location selection.
#     TRUE:  display the general location selection.
#
# Returns:
#   A ggplot object containing the geographical legend.
# ============================================================
legend_geo <- function(info_table, gen = FALSE) {

  # Select the locations to display and define the number
  # of columns in the legend.
  if (gen) {
    selected_locs <- c("hon", "boc", "bel", "gun", "qui", "pri", "bar", "arc", "flk", "are", "ala")
    n_cols <- 11
  } else {
    selected_locs <- c("boc", "uvi", "bel", "flo", "tob")
    n_cols <- 5
  }

  # Retain only the selected locations.
  legend_info <- info_table %>%
    dplyr::filter(geo %in% selected_locs)

  # Associate each location code with its colour.
  color_map <- setNames(legend_info$Color, legend_info$geo)

  # The geographical legend is displayed in a single row.
  n_rows <- 1

  # Calculate the position of each location in the legend.
  legend_df <- legend_info %>%
    mutate(idx = row_number(),
          row = n_rows - ((idx - 1) %/% n_cols + 1),   # vertical position
          col = ((idx - 1) %% n_cols) * 0.5,           # horizontal position
          y_dot = row,                                 # adjust vertical dot position
          y_logo = row,                                # logo y
          y_text = row)                                # text y

  # Build the legend with coloured dots and location names.  
  legend_plot <- ggplot(legend_df) +
  geom_point(aes(x = col - 0.15, y = y_dot, color = geo), size = 10, show.legend = FALSE) +
  scale_color_manual(values = color_map) +
  geom_text(aes(x = col, y = y_text, label = Locations), size = 8, hjust = 1, vjust = 2, fontface = "bold") +
  theme_void() +
  theme(plot.margin = margin(0.3,0,3,0)) +
  coord_cartesian(clip = "off")

  return(legend_plot)

}


# ============================================================
# FUNCTION: pca_plot()
# ============================================================
# Description:
#   Generate a PCA scatter plot using species or geographical
#   location as the grouping and colouring variable.
#
#   The plot includes individual samples, group ellipses,
#   centroids and an annotated title.
#
# Arguments:
#   pca_data:
#     Data frame containing PCA scores and sample metadata.
#     Must include the selected PC columns, 'spec' and 'geo'.
#
#   pc_first:
#     Name of the principal component plotted on the x-axis
#     (e.g. "PC1").
#
#   pc_second:
#     Name of the principal component plotted on the y-axis
#     (e.g. "PC2").
#
#   species_info:
#     Species metadata table containing 'spec', 'Species',
#     'Color' and 'link' columns.
#
#   geo_info:
#     Geographical metadata table containing 'geo',
#     'Locations' and 'Color' columns.
#
#   var:
#     Data frame containing the proportion of variance
#     explained by each principal component in column 'X0'.
#
#   color_by:
#     Variable used to group and colour samples:
#       "species"  = colour samples by species.
#       "location" = colour samples by geographical location.
#
#   extract_legend:
#     If TRUE, displays the plot legend at the bottom.
#     If FALSE, hides the legend.
#
#   legend_rows:
#     Number of rows used to arrange the legend.
#
# Returns:
#   An annotated ggplot object containing the PCA scatter plot.
#
# Requirements:
#   Uses ggplot2, dplyr, ggimage, ggtext, ggpubr and scales.
# ============================================================
pca_plot <- function(pca_data, pc_first, pc_second, species_info, geo_info, var, color_by = "species", extract_legend = FALSE, legend_rows = 2) {

  # ----------------------------------------------------------
  # 1. Select the grouping variable and corresponding colours
  # ----------------------------------------------------------
  color_by <- match.arg(color_by, c("species", "location"))
  
  if (color_by == "species") {
    group_col <- "spec"
    info_table <- species_info
    color_map <- setNames(info_table$Color, info_table$spec)
    label_map <- setNames(
      paste0("<img src='", info_table$link, "' width='90' /><br>*H. ", info_table$Species, "*"),
      info_table$spec)
  } else {
    group_col <- "geo"
    info_table <- geo_info
    color_map <- setNames(info_table$Color, info_table$geo)
    label_map <- setNames(info_table$Locations, info_table$geo)
  }

  # ----------------------------------------------------------
  # 2. Add species or location information to the PCA data
  # ----------------------------------------------------------
  plot_data <- pca_data %>%
    left_join(info_table, by = group_col)
  
  # ----------------------------------------------------------
  # 3. Calculate the centroid of each group
  # ----------------------------------------------------------
  centroids <- plot_data %>%
    group_by(.data[[group_col]]) %>%
    summarise(x = mean(.data[[pc_first]], na.rm = TRUE),
              y = mean(.data[[pc_second]], na.rm = TRUE),
              Color = first(Color),
              link = if (color_by == "species") first(link) else NA_character_,
              .groups = "drop")

  # ----------------------------------------------------------
  # 4. Prepare optional species logos for the centroids
  # ----------------------------------------------------------
  if (color_by == "species" && "link" %in% names(centroids)) {
    add_logos <- geom_image(
        data = centroids,
        aes(x = x, y = y, image = link),
        inherit.aes=FALSE,
        vjust = 1, hjust = 0, size = 0.12, asp = 1.1, alpha = 1
      )
  } else {
    add_logos <- NULL
  }

  # ----------------------------------------------------------
  # 5. Build the PCA scatter plot
  # ----------------------------------------------------------
  p <- ggplot(plot_data, aes(x = .data[[pc_first]], y = .data[[pc_second]], color = .data[[group_col]])) +
    # Plot individual samples.
    geom_point(size = 4, alpha = 1) +
    # Add an ellipse around each group.    
    stat_ellipse(aes(color = .data[[group_col]]), linetype = 5, lwd = 1.5) +
    # Add centroid positions (currently transparent).    
    geom_point(data = centroids, aes(x = x, y = y, color = .data[[group_col]]), size = 15, alpha = 0) +
    # Apply the selected colour palette and legend labels.
    scale_color_manual(values = color_map, labels = label_map) +
    # Format the plot and legend.    
    theme(
      legend.position = if (extract_legend) "bottom" else "none",
      legend.box = "horizontal",
      legend.title = element_blank(),
      legend.text = element_markdown(size = 40),
      panel.background = element_blank(),
      # panel.border = element_rect(color = "black", fill = NA, size = 1),
      panel.border = element_blank(),
      axis.line = element_line(color = "black", linewidth = 0.8),
      axis.text = element_text(size = 22),
      axis.title = element_text(size = 27),
      plot.margin = margin(5,3,0,0)
    ) +
    # Display PCA coordinates in thousands.    
    scale_x_continuous(position = "bottom",labels = unit_format(unit = "k", scale = 1e-3)) +
    scale_y_continuous(labels = unit_format(unit = "k", scale = 1e-3)) +
    # Include the percentage of variance explained in each axis.
    labs(
      x = paste0(pc_first," (", format(round(var$X0[as.numeric(str_sub(pc_first, 3, -1))] * 100, 1), nsmall = 1), "%)"),
      y = paste0(pc_second," (", format(round(var$X0[as.numeric(str_sub(pc_second, 3, -1))] * 100, 1), nsmall = 1), "%)")
    ) +
    guides(color = guide_legend(nrow = legend_rows))

  # ----------------------------------------------------------
  # 6. Determine the plot title
  # ----------------------------------------------------------
  title_val <- NULL
  
  if (color_by == "species") {
    # When comparing species, use the geographical location
    # as the plot title.
    geo_val <- unique(plot_data$geo)
    print(geo_val)
    print(length(geo_val))
    if (length(geo_val) == 1) {
      title_val <- geo_info$Locations[geo_info$geo == geo_val]
      if (title_val=="Panama") {
        title_val <- "Panama"
      } else if (title_val=="USVI") {
        title_val <- "USVI"
      } else if (title_val=="Belize") {
        title_val <- "Belize"
      } else if (title_val=="Florida Keys") {
        title_val <- "Florida Keys"
      } else if (title_val=="Tobago") {
        title_val <- "Tobago"
      } else if (title_val=="Mexico") {
        title_val <- "Mexico"
      } else if (title_val=="Honduras") { 
        title_val <- "Honduras"
      } else if (title_val=="Puerto Rico") { 
        title_val <- "Puerto Rico"
      } else {
        title_val <- ""
      }
    } else {
      title_val <- "Greater Caribbean"
    }
  } else if (color_by == "location") {
    # When comparing locations, use the species name
    # as the plot title.
    spec_val <- unique(plot_data$spec)
    if (length(spec_val) == 1) {
      title_val <- paste0("H. ", species_info$Species[species_info$spec == spec_val])
      if (title_val=="H. puella") {
        title_val <- "(a) H. puella"
      } else if (title_val=="H. nigricans") {
        title_val <- "(b) H. nigricans"
      } else if (title_val=="H. unicolor") {
        title_val <- "(c) H. unicolor"
      } else if (title_val=="H. chlorurus") {
        title_val <- "(d) H. chlorurus"
      } else if (title_val=="H. aberrans") {
        title_val <- "(e) H. aberrans"
      } else if (title_val=="H. indigo") {
        title_val <- "(f) H. indigo"
      } else {
        title_val <- ""
      }
    }
  } else {
    title_val <- "Greater Caribbean"
  }
  print(title_val)

  # ----------------------------------------------------------
  # 7. Add the title and return the plot
  # ----------------------------------------------------------
  if (color_by == "species") {
    p_annot <- annotate_figure(
      p,
      top = text_grob(title_val, color = "black", face = "bold", size = 30, x = unit(2, "lines"), vjust=0.5, hjust=0)#, fig.lab.pos = "top.left"
    )
  } else if (color_by == "location" && pc_first=="PC1") {
      p_annot <- annotate_figure(
      p,
      top = text_grob(title_val, color = "black", face = "bold.italic", size = 30, x = unit(0, "lines"), vjust=0, hjust=0)#, fig.lab.pos = "top.left"
    )
  } else {
    p_annot <- annotate_figure(
      p,
      top = text_grob("   ",color = "black", face = "bold.italic", size = 30, x = unit(0, "lines"), vjust=0, hjust=0)
    )
  }
    
  return(p_annot)

}


# ============================================================
# FUNCTION: plot_variance()
# ============================================================
# Description:
#   Plot the proportion of variance explained by each
#   principal component.
#
# Arguments:
#   var:
#     Data frame or matrix containing the variance explained
#     by each principal component.
#
#   loc_name:
#     Location name. Currently retained for compatibility
#     but not used in the plot.
#
# Returns:
#   A ggplot object showing the variance explained by each PC.
#
# Notes:
#   The function assumes that variance values are proportions
#   (e.g. 0.25 represents 25%).
# ============================================================
plot_variance <- function(var, loc_name) {

  # Convert the input to a data frame.
  var <- as.data.frame(var)

  # Standardise the column names depending on the input format.
  if (ncol(var) == 2) {
    colnames(var) <- c("PC", "Variance")
  } else if (ncol(var) == 1) {
    var$PC <- seq_len(nrow(var))
    colnames(var) <- c("Variance", "PC")
  }
  
  # Plot the percentage of variance explained by each PC.
  p <- ggplot(var, aes(x = as.factor(PC + 1), y = Variance)) +
    geom_col(fill = "steelblue") +
    geom_text(aes(label = sprintf("%.1f%%", Variance * 100)),
              vjust = -0.5, size = 3) +
    labs(x = "Principal Component", 
         y = "Explained variance (%)"#,
        #  title = paste0("Explained variance - ", loc_name)
         ) +
    theme_minimal(base_size = 12)
  
  return(p)
}


# ============================================================
# FUNCTION: perm_f()
# ============================================================
# Description:
#   Perform pairwise PERMANOVA comparisons between species
#   or geographical locations using the first 15 PCA axes.
#
#   Results are displayed as a combined heatmap:
#     Upper triangle: R² values.
#     Lower triangle: F.Model values.
#     Significance: squares for non-significant comparisons
#                   and circles for significant comparisons.
#
# Arguments:
#   pc_table:
#     Data frame containing PCA scores and sample metadata.
#     Must include the first 15 PC columns, as well as
#     'images', 'sample', 'spec' and 'geo'.
#
#   species_col:
#     Species metadata table containing 'spec' and 'Color'.
#
#   geo_map:
#     Location metadata table containing 'geo' and 'Locations'.
#
#   color_by:
#     Grouping variable:
#       "species"  = compare species.
#       "location" = compare geographical locations.
#
# Returns:
#   An annotated ggplot heatmap showing pairwise PERMANOVA
#   results.
#
# Requirements:
#   Uses pairwiseAdonis, dplyr, tidyr, reshape2, ggplot2,
#   ggnewscale and scales.
#
# Notes:
#   Groups containing fewer than five samples are excluded.
#   The analysis uses Euclidean distances calculated from
#   the first 15 PCA axes and 10,000 permutations.
# ============================================================
perm_f <- function(pc_table, species_col, geo_map, color_by = "species") {

  # ----------------------------------------------------------
  # 1. Select the grouping variable
  # ----------------------------------------------------------
  color_by <- match.arg(color_by, c("species", "location"))

  # Correct a known species-code error in the sample metadata.
  pc_table <- pc_table %>%
    mutate(
      # Fix specific naming error
      spec = ifelse(
        images == "PL17_160pueflo-l1-s4-f4-c2-d1.png",
        "flo", spec
      )
    )

  # ----------------------------------------------------------
  # 2. Exclude groups containing fewer than five individuals
  # ----------------------------------------------------------
  if (color_by == "species") {
    keep <- names(table(pc_table$spec)[table(pc_table$spec) >= 5])
    pc_table <- pc_table %>% filter(spec %in% keep)
    pc_table$group <- factor(pc_table$spec)

  } else if (color_by == "location") {
    keep <- names(table(pc_table$geo)[table(pc_table$geo) >= 5])
    pc_table <- pc_table %>% filter(geo %in% keep)
    pc_table$group <- factor(pc_table$geo)
  }

  # ----------------------------------------------------------
  # 3. Prepare PCA data and calculate Euclidean distances
  # ----------------------------------------------------------
  PC_table_ordered <- pc_table[order(pc_table$group), ]
  rownames(PC_table_ordered) <- PC_table_ordered$sample

  # Calculate distances using the first 15 principal components.
  dist_t <- dist(PC_table_ordered[, 1:15], method = "euclidean")

  # ----------------------------------------------------------
  # 4. Perform pairwise PERMANOVA
  # ----------------------------------------------------------
  pairwise_result <- pairwise.adonis(
    dist_t,
    PC_table_ordered$group,
    perm = 10000
  )

  # ----------------------------------------------------------
  # 5. Convert pairwise results into square matrices
  # ----------------------------------------------------------
  # Each pairwise comparison is initially represented by
  # one row (e.g. species A vs species B).
  #
  # The results are mirrored to create symmetric matrices.
  # These matrices are then reshaped for plotting.
  #
  # R², F.Model and adjusted p-values are processed separately.
  vis_R <- pairwise_result %>%
    separate(pairs, into = c("group1", "group2"), sep = " vs ") %>%
    select(group1, group2, R2)

  vis_R_sym <- bind_rows(
    vis_R,
    vis_R %>% rename(group1 = group2, group2 = group1)
  )

  all_R_groups <- unique(c(vis_R$group1, vis_R$group2))

  vis_R_complete <- vis_R_sym %>%
    complete(
      group1 = all_R_groups,
      group2 = all_R_groups,
      fill = list(R2 = NA)
    )

  visH_R <- dcast(
    vis_R_complete,
    group1 ~ group2,
    value.var = "R2"
  ) %>%
    complete(group1 = levels(pc_table$group), fill = list()) %>%
    select(group1, intersect(levels(pc_table$group), colnames(.)))

  vis_F <- pairwise_result %>%
    separate(pairs, into = c("group1", "group2"), sep = " vs ") %>%
    select(group1, group2, F.Model)

  vis_F_sym <- bind_rows(
    vis_F,
    vis_F %>% rename(group1 = group2, group2 = group1)
  )

  all_F_groups <- unique(c(vis_F$group1, vis_F$group2))

  vis_F_complete <- vis_F_sym %>%
    complete(
      group1 = all_F_groups,
      group2 = all_F_groups,
      fill = list(F.Model = NA)
    )

  visH_F <- dcast(
    vis_F_complete,
    group1 ~ group2,
    value.var = "F.Model"
  ) %>%
    complete(group1 = levels(pc_table$group), fill = list()) %>%
    select(group1, intersect(levels(pc_table$group), colnames(.)))

  vis_p <- pairwise_result %>%
    separate(pairs, into = c("group1", "group2"), sep = " vs ") %>%
    select(group1, group2, p.adjusted)

  vis_p_sym <- bind_rows(
    vis_p,
    vis_p %>% rename(group1 = group2, group2 = group1)
  )

  all_p_groups <- unique(c(vis_p$group1, vis_p$group2))

  vis_p_complete <- vis_p_sym %>%
    complete(
      group1 = all_p_groups,
      group2 = all_p_groups,
      fill = list(p.adjusted = NA)
    )

  visH_p <- dcast(
    vis_p_complete,
    group1 ~ group2,
    value.var = "p.adjusted"
  ) %>%
    complete(group1 = levels(pc_table$group), fill = list()) %>%
    select(group1, intersect(levels(pc_table$group), colnames(.)))

  visH_R <- visH_R[
    match(visH_F$group1, visH_R$group1),
    c("group1", visH_F$group1)
  ]

  visH_F <- visH_F[
    match(visH_R$group1, visH_F$group1),
    c("group1", visH_R$group1)
  ]

  visH_p <- visH_p[
    match(visH_R$group1, visH_p$group1),
    c("group1", visH_R$group1)
  ]

  mat_R <- as.matrix(visH_R[, -1])
  rownames(mat_R) <- visH_R$group1
  mat_R[lower.tri(mat_R, diag = TRUE)] <- NA
  visH_R[, -1] <- mat_R

  melt_R <- melt(visH_R, id.vars = "group1")
  melt_R$value <- as.numeric(melt_R$value)

  mat_F <- as.matrix(visH_F[, -1])
  rownames(mat_F) <- visH_F$group1
  mat_F[upper.tri(mat_F, diag = TRUE)] <- NA
  visH_F[, -1] <- mat_F

  melt_F <- melt(visH_F, id.vars = "group1")
  melt_F$value <- as.numeric(melt_F$value)

  mat_p <- as.matrix(visH_p[, -1])
  rownames(mat_p) <- visH_p$group1
  mat_p[upper.tri(mat_p, diag = TRUE)] <- NA
  visH_p[, -1] <- mat_p

  melt_p <- melt(visH_p, id.vars = "group1")
  melt_p$value <- as.numeric(melt_p$value)

  # ----------------------------------------------------------
  # 6. Prepare plotting data and significance information
  # ----------------------------------------------------------
  # Join adjusted p-values to the R² and F.Model values.
  # This allows significant and non-significant comparisons
  # to be displayed using different shapes.
  group_levels <- levels(pc_table$group)

  p_lookup <- vis_p_sym %>%
    mutate(
      group1 = as.character(group1),
      group2 = as.character(group2),
      p = as.numeric(as.character(p.adjusted))
    ) %>%
    select(group1, group2, p) %>%
    distinct()

  # Add p-values to R² data
  melt_R_plot <- melt_R %>%
    transmute(
      group1 = as.character(group1),
      group2 = as.character(variable),
      value = as.numeric(value)
    ) %>%
    left_join(p_lookup, by = c("group1", "group2"))

  # Add p-values to F data
  melt_F_plot <- melt_F %>%
    transmute(
      group1 = as.character(group1),
      group2 = as.character(variable),
      value = as.numeric(value)
    ) %>%
    left_join(p_lookup, by = c("group1", "group2"))

  # ----------------------------------------------------------
  # 7. Prepare species or location labels and colours
  # ----------------------------------------------------------
  if (color_by == "species") {

    # Match species codes to their colours
    species_colors <- setNames(
      as.character(species_col$Color),
      as.character(species_col$spec)
    )

    axis_cols <- species_colors[group_levels]

    if (any(is.na(axis_cols))) {
      stop(
        "Missing species colours in species_col for: ",
        paste(group_levels[is.na(axis_cols)], collapse = ", ")
      )
    }

    # Add one extra column and row for the colour blocks
    strip_left <- ".strip_left"
    strip_bottom <- ".strip_bottom"

    x_levels <- c(strip_left, group_levels)
    y_levels <- c(strip_bottom, group_levels)

    # Colour blocks along the x-axis
    x_strip <- data.frame(
      group1 = factor(group_levels, levels = x_levels),
      group2 = factor(
        rep(strip_bottom, length(group_levels)),
        levels = y_levels
      ),
      Color = unname(axis_cols)
    )

    # Colour blocks along the y-axis
    y_strip <- data.frame(
      group1 = factor(
        rep(strip_left, length(group_levels)),
        levels = x_levels
      ),
      group2 = factor(group_levels, levels = y_levels),
      Color = unname(axis_cols)
    )

    # Set factor levels for heatmap data
    melt_R_plot <- melt_R_plot %>%
      mutate(
        group1 = factor(group1, levels = x_levels),
        group2 = factor(group2, levels = y_levels)
      )

    melt_F_plot <- melt_F_plot %>%
      mutate(
        group1 = factor(group1, levels = x_levels),
        group2 = factor(group2, levels = y_levels)
      )

  } else {

    # Location labels
    location_map <- setNames(
      as.character(geo_map$Locations),
      as.character(geo_map$geo)
    )

    axis_labels <- location_map[group_levels]
    axis_labels[is.na(axis_labels)] <- group_levels[is.na(axis_labels)]

    melt_R_plot <- melt_R_plot %>%
      mutate(
        group1 = factor(group1, levels = group_levels),
        group2 = factor(group2, levels = group_levels)
      )

    melt_F_plot <- melt_F_plot %>%
      mutate(
        group1 = factor(group1, levels = group_levels),
        group2 = factor(group2, levels = group_levels)
      )
  }

  # ----------------------------------------------------------
  # 8. Build the heatmap
  # ----------------------------------------------------------
  # Upper triangle: R².
  # Lower triangle: F.Model.
  # Non-significant comparisons: squares.
  # Significant comparisons: circles.
  p <- ggplot()

  # ---- Add species colour blocks ----
  if (color_by == "species") {
    p <- p +
      geom_tile(
        data = x_strip,
        aes(x = group1, y = group2, fill = Color),
        inherit.aes = FALSE,
        width = 1,
        height = 0.3
      ) +
      geom_tile(
        data = y_strip,
        aes(x = group1, y = group2, fill = Color),
        inherit.aes = FALSE,
        width = 0.3,
        height = 1
      ) +
      scale_fill_identity(guide = "none") +
      ggnewscale::new_scale_fill()
  }

  # ---- R²: upper triangle ----
  # Non-significant comparisons: squares
  p <- p +
    geom_tile(
      data = melt_R_plot %>%
        filter(!is.na(value), !is.na(p), p >= 0.05),
      aes(x = group1, y = group2, fill = value),
      color = "black",
      linewidth = 1
    ) +

    # Significant comparisons: circles
    geom_point(
      data = melt_R_plot %>%
        filter(!is.na(value), !is.na(p), p < 0.05),
      aes(x = group1, y = group2, colour = value, fill = value),
      shape = 21,
      size = 10
    ) +

    # geom_text(
    #   data = melt_R_plot %>%
    #     filter(!is.na(value), !is.na(p), p < 0.05),
    #   aes(x = group1, y = group2),
    #   label = "*",
    #   color = "black",
    #   fontface = "bold",
    #   size = 7
    # ) +

    scale_fill_gradient(
      low = "#ffead1",
      high = "#fdae53",
      na.value = "transparent",
      name = "R²",
      limits = range(melt_R_plot$value, na.rm = TRUE),
      breaks = function(limits) limits,
      labels = scales::label_number(
        accuracy = 0.1,
        decimal.mark = ","
      ),
      guide = guide_colorbar(
        direction = "horizontal",
        position = "top",
        theme = theme(
          legend.justification = c(0.9, 0.5),
          legend.title.position = "left",
          legend.title = element_text(vjust=1.5),
          legend.key.width = unit(5, "cm"),
          legend.key.height = unit(0.6, "cm")
        )
      )
    ) +

    scale_colour_gradient(
      low = "#ffead1",
      high = "#fdae53",
      limits = range(melt_R_plot$value, na.rm = TRUE),
      guide = "none"
    ) +

    ggnewscale::new_scale_fill() +
    ggnewscale::new_scale_color()

  # ---- F: lower triangle ----
  # Non-significant comparisons: squares
  p <- p +
    geom_tile(
      data = melt_F_plot %>%
        filter(!is.na(value), !is.na(p), p >= 0.05),
      aes(x = group1, y = group2, fill = value),
      color = "black",
      linewidth = 1
    ) +

    # Significant comparisons: circles
    geom_point(
      data = melt_F_plot %>%
        filter(!is.na(value), !is.na(p), p < 0.05),
      aes(x = group1, y = group2, colour = value, fill = value),
      shape = 21,
      size = 10
    ) +

    # geom_text(
    #   data = melt_F_plot %>%
    #     filter(!is.na(value), !is.na(p), p < 0.05),
    #   aes(x = group1, y = group2),
    #   label = "*",
    #   color = "black",
    #   fontface = "bold",
    #   size = 7
    # ) +

    scale_fill_gradient(
      low = "#ffedec",
      high = "#ff5c52",
      na.value = "transparent",
      name = "F",
      limits = range(melt_F_plot$value, na.rm = TRUE),
      breaks = function(limits) limits,
      labels = scales::label_number(
        accuracy = 0.1,
        decimal.mark = ","
      )
    ) +

    scale_colour_gradient(
      low = "#ffedec",
      high = "#ff5c52",
      limits = range(melt_F_plot$value, na.rm = TRUE),
      guide = "none"
    )

    # ---- Significance legend ----
  if (length(group_levels) > 10) {
    legend_data <- data.frame(
      group1 = factor(
        rep(group_levels[1], 2),
        levels = levels(melt_F_plot$group1)
      ),
      group2 = factor(
        rep(group_levels[1], 2),
        levels = levels(melt_F_plot$group2)
      ),
      significance = factor(
        c("ns", "*"),
        levels = c("ns", "*")
      )
    )

    p <- p +
      geom_point(
        data = legend_data,
        aes(x = group1, y = group2, shape = significance),
        inherit.aes = FALSE,
        colour = "black",
        fill = "white",
        size = 10,
        alpha = 0,
        show.legend = TRUE
      ) +
      scale_shape_manual(
        name = "",
        values = c("ns" = 22, "*" = 21),
        guide = guide_legend(
          order = 1,
          override.aes = list(
            alpha = 1,
            fontface = "bold",
            colour = "black",
            fill = c("white", "black"),
            size = 15
          )
        )
      )
  }

  # ----------------------------------------------------------
  # 9. Add axis labels, legend and title
  # ----------------------------------------------------------
  if (color_by == "species") {

    p <- p +
      scale_x_discrete(
        limits = x_levels,
        breaks = group_levels,
        labels = rep("", length(group_levels)),
        drop = FALSE
      ) +
      scale_y_discrete(
        limits = y_levels,
        breaks = group_levels,
        labels = rep("", length(group_levels)),
        drop = FALSE
      ) +
      theme(
        axis.text.x = element_blank(),
        axis.text.y = element_blank()
      )

  } else {

    p <- p +
      scale_x_discrete(
        limits = group_levels,
        labels = unname(axis_labels),
        drop = FALSE
      ) +
      scale_y_discrete(
        limits = group_levels,
        labels = unname(axis_labels),
        drop = FALSE
      ) +
      theme(
        axis.text.x = element_text(angle = 0, size = 12),
        axis.text.y = element_text(size = 12)
      )
  }

  # ---- General plot formatting ----
  p <- p +
    labs(x = "", y = "") +
    theme_minimal() +
    theme(
      legend.position = "right",
      legend.direction = "vertical",
      legend.box = "vertical",
      legend.text = element_text(size = 20, hjust = 0.5),
      legend.title = element_text(size = 30),
      legend.key.height = unit(1, "cm"),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.ticks = element_blank(),
      aspect.ratio = 1
    )

  if (color_by == "species") {

    geo_val <- unique(pc_table$geo)

    title_val <- if (length(geo_val) == 1) {
      geo_map$Locations[geo_map$geo == geo_val]
    } else {
      ""
    }

    if (title_val == "Panama") {
      title_val <- ""
    } else if (title_val == "USVI") {
      title_val <- ""
    } else if (title_val == "") {
      title_val <- ""
    } else if (title_val == "Florida Keys") {
      title_val <- ""
    } else if (title_val == "Tobago") {
      title_val <- ""
    } else if (title_val == "Mexico") {
      title_val <- ""
    } else {
      title_val <- ""
    }

  } else if (color_by == "location") {

    species_val <- unique(pc_table$spec)
    title_val <- ""
  }

  # ---- Annotate with location title ----
  p_annot <- p +
    labs(title = title_val) +
    theme(
      plot.title = element_text(
        hjust = 0,
        face = "bold",
        size = 30,
        margin = margin(b = 5)
      )
    )

  return(p_annot)
}


# ============================================================
# FUNCTION: hierClustering()
# ============================================================
# Description:
#   Perform hierarchical clustering using the first 15 scaled
#   principal components (PCs). Samples are clustered using
#   Euclidean distances and Ward's clustering method.
#   Tree tips can be coloured by species or sampling location.
#
# Arguments:
#   data_path:
#     Directory containing the PCA input files.
#
#   pca_file:
#     PCA CSV file. Must contain an "images" column with
#     sample image filenames.
#
#   species_col:
#     Data frame containing species colour information.
#     Must include the columns "spec", "Color" and "Species".
#
#   geo_map:
#     Data frame containing sampling location colour information.
#     Must include the columns "geo", "Color" and "Locations".
#
#   color_by:
#     Defines how tree tips are coloured:
#     "species" (default) or "location".
#
#   extract_legend:
#     If TRUE, return only the plot legend.
#     If FALSE, return the annotated clustering tree.
#
#   legend_rows:
#     Number of columns used when extracting the legend.
#     Default is 2.
#
# Returns:
#   An annotated hierarchical clustering tree, or a legend
#   if extract_legend = TRUE.
#
# Notes:
#   The function uses the first 15 PCs, which are scaled
#   before calculating Euclidean distances.
#   Clustering is performed using the Ward.D method.
# ============================================================
hierClustering <- function(data_path, pca_file, species_col, geo_map, color_by = "species", extract_legend = FALSE, legend_rows = 2) {

  # -----------------------------
  # 1. Load and prepare PCA data
  # -----------------------------
  # Read PCA results, correct a known sample-name error,
  # and extract sample labels from the image filenames.
  # Retain only the first 15 principal components.
  pca_t <- read.csv(file.path(data_path, pca_file), header = TRUE) %>%
    mutate(
      # Fix specific naming error
      images = ifelse(images == "PL17_160pueflo-l1-s4-f4-c2-d1.png",
                      "PL17_160floflo-l1-s4-f4-c2-d1.png", images),
      label = gsub("-.*", "", images)
    ) %>%
    select(label, everything(), -X, -images) %>%
    column_to_rownames(var = "label") %>%
    select(1:15)   # always 15 PCs
  
  # Scale PCA values before calculating distances.
  pca_scaled <- scale(pca_t)
  
  # -----------------------------
  # 2. Perform hierarchical clustering
  # -----------------------------
  # Calculate Euclidean distances between samples and
  # perform hierarchical clustering using Ward's method.
  d <- dist(pca_scaled, method = "euclidean")
  hc <- hclust(d, method = "ward.D")
  
  # Extract tree data and assign species and location codes
  # based on the sample labels.
  tree <- ggtree(hc)$data %>%
    mutate(
      spec = if_else(isTip, str_sub(label, -6, -4), "ungrouped"),
      geo  = if_else(isTip, str_sub(label, -3, -1), "ungrouped")
    )
  
  # -----------------------------
  # 3. Select color mode
  # -----------------------------
  color_by <- match.arg(color_by, c("species", "location"))
  
  if (color_by == "species") {
    color_table <- species_col
    color_table$spec <- tolower(trimws(color_table$spec))
    color_map <- setNames(color_table$Color, color_table$spec)
    group_col <- "spec"
    legend_name <- "Species"
  } else {
    color_table <- geo_map
    color_table$geo <- tolower(trimws(color_table$geo))
    color_map <- setNames(color_table$Color, color_table$geo)
    group_col <- "geo"
    legend_name <- "Location"
  }

  # -----------------------------
  # 4. Join color info
  # -----------------------------
  scol <- tree %>%
    left_join(color_table, by = setNames(group_col, group_col)) %>%
    replace_na(list(Color = "gray20")) %>%
    pull(Color)
  
  # -----------------------------
  # 5. Plot tree
  # -----------------------------
  t <- ggtree(hc, layout = "fan", size = 0.5, color = scol) %<+% tree +
    geom_tippoint(aes(color = .data[[group_col]]), size = 3, alpha = 0.5) +
    scale_color_manual(values = color_map, name = legend_name) +
    theme(
      legend.position = ifelse(extract_legend, "right", "none"),
      plot.title = element_text(size = 14, color = "gray20", face = "bold"),
      plot.subtitle = element_text(size = 10, color = "gray20")
    )

  # Extend terminal branches (multiply x for tip nodes)
  t$data$x <- ifelse(t$data$isTip, t$data$x * 1.2, t$data$x)
  
  # -----------------------------
  # 6. Get title
  # -----------------------------
  title_val <- NULL

  if (!(str_detect(pca_file, "lab_571_"))) {
    if(color_by == "species"){
      geo_val <- unique(tree$geo)[1]
      title_val <- geo_map$Locations[geo_map$geo == geo_val]
      if (title_val=="Panama") {
        title_val <- "(e) Panama"
      } else if (title_val=="USVI") {
        title_val <- "(f) USVI"
      } else if (title_val=="Belize") {
        title_val <- "(d) Belize"
      } else if (title_val=="Florida Keys") {
        title_val <- "(c) Florida Keys"
      } else if (title_val=="Tobago") {
        title_val <- "(b) Tobago"
      } else if (title_val=="Mexico") {
        title_val <- "(a) Mexico"
      } else {
        title_val <- ""
      }
    } else if (color_by == "location"){
      species_val <- unique(tree$spec)[1]
      title_val <- "" #if (length(species_val) == 1) paste0("H. ", species_col$Species[species_col$spec == species_val]) else ""
    }
  } else {
    title_val <- NULL
  }
  
  # -----------------------------
  # 7. Return legend or annotated tree
  # -----------------------------
  if (extract_legend) {
    legend <- cowplot::get_legend(
      t + guides(color = guide_legend(ncol = legend_rows))
    )
    return(legend)
  } else {      # ---- Annotate with location title ----
    t_annot <- annotate_figure(
      t,
      top = text_grob(title_val, color = "black", face = "bold", size = 20, x = unit(0, "lines"), vjust=0, hjust=0)#, fig.lab.pos = "top.left"
    )
    return(t_annot)
  }
}


# ============================================================
# FUNCTION: heat_plots()
# ============================================================
# Description:
#   Generate annotated heatmaps of selected principal
#   components (PCs) using pre-generated PNG images.
#   The heatmaps are arranged vertically and combined with
#   a shared legend and a title based on the selected
#   colouring mode (species or location).
#
# Arguments:
#   im_p:
#     Directory containing the PC heatmap image files.
#
#   name:
#     Filename prefix used to identify the images.
#     Must contain a three-letter geographic or species code
#     immediately before the first number (e.g. "lab_boc229").
#
#   pcs:
#     Numeric vector specifying the principal components
#     to plot (e.g. c(1, 3)).
#
#   spec_map:
#     Data frame containing species information.
#     Must include the columns "Species", "spec" and "Color".
#
#   geo_map:
#     Data frame containing geographic location information.
#     Must include the columns "Locations", "geo" and "Color".
#
#   color_by:
#     Defines the grouping represented by the heatmap:
#     "species" (default) compares species within a location,
#     while "location" compares locations within a species.
#
# Returns:
#   A combined plot object containing the selected PC heatmaps,
#   the shared legend and an annotated title.
#
# Notes:
#   The function assumes that PC images are available as PNG
#   files named:
#     <name>_<pc>_originalrescaled.png
#
#   Image cropping coordinates are hard-coded and assume
#   images with dimensions of 1000 x 684 pixels.
#
#   The title is determined from the three-letter code
#   extracted from the filename prefix.
#
#   The helper function load_pc_img() is defined internally
#   and is used to load, crop and annotate each PC image.
# ============================================================
heat_plots <- function(im_p, name, pcs, spec_map, geo_map, color_by = "species") {
  
  # -----------------------------
  # 1. Load and crop PC images
  # -----------------------------
  # Define an internal helper function to load the PNG image
  # corresponding to a PC, crop the image and add a PC label.
  load_pc_img <- function(pc) {

    # Construct the image filename and check that it exists.
    file <- file.path(im_p, paste0(name, "_", pc, "_originalrescaled.png"))
    if (!file.exists(file)) stop(paste("Missing image file:", file))  

    # Read the image and crop the main heatmap area.    
    img <- readPNG(file)
    grob <- rasterGrob(img[1:500,100:1100,], interpolate = TRUE)

    # Add the principal component label above the heatmap.
    grob <- annotate_figure(grob, top = text_grob(
      pc,
      color = "black", face = "bold", size = 20,
      x = unit(2, "pt"), hjust = -1, vjust = 1
    ))
    return(grob)
  }
  
  # -----------------------------
  # 2. Generate heatmaps
  # -----------------------------
  # Apply the helper function to each selected PC.
  plots <- lapply(pcs, load_pc_img)
  
  # -----------------------------
  # 3. Extract the shared legend
  # -----------------------------
  # Use the image corresponding to the last selected PC
  # as the source of the legend.
  file_last <- file.path(im_p, paste0(name, "_", tail(pcs,1), "_originalrescaled.png"))
  if (!file.exists(file_last)) stop(paste("Missing legend source image:", file_last))

  # Read the image and crop the legend area.  
  img_last <- readPNG(file_last)
  legend <- rasterGrob(img_last[600:684,,], interpolate = TRUE)
  
  # -----------------------------
  # 4. Combine heatmaps and legend
  # -----------------------------
  # Arrange the selected PC heatmaps vertically, with the
  # shared legend displayed underneath.
  combined <- ggarrange(plotlist = c(plots, list(legend)), 
                        nrow = length(pcs)+1, 
                        heights = c(rep(1, length(pcs)), 0.3),
                        align = "v")
  
  # -----------------------------
  # 5. Extract geographic or species code
  # -----------------------------
  # Identify the three-letter code located immediately
  # before the first number in the filename prefix.
  abbrev <- sub(".*?([a-z]{3})(?=[0-9]).*", "\\1", name, perl = TRUE)
  
  # -----------------------------
  # 6. Determine plot title
  # -----------------------------
  if (color_by == "species") {

    # When comparing species within a location, use the
    # corresponding geographic location name as the title.
    if (abbrev %in% geo_map$geo) {
      title_val <- geo_map$Locations[match(abbrev, geo_map$geo)]

      # Add panel labels to the selected locations.
      if (title_val=="Panama") {
        title_val <- "(e) Panama"
      } else if (title_val=="USVI") {
        title_val <- "(f) USVI"
      } else if (title_val=="Belize") {
        title_val <- "(d) Belize"
      } else if (title_val=="Florida Keys") {
        title_val <- "(c) Florida Keys"
      } else if (title_val=="Tobago") {
        title_val <- "(b) Tobago"
      } else if (title_val=="Mexico") {
        title_val <- "(a) Mexico"
      } else {
        title_val <- ""
      }
    } else {
      # Leave the title empty if the geographic code is
      # not found in the location metadata.
      title_val <- ""
    }
    
  } else if (color_by == "location") {

    # When comparing locations within a species, retrieve
    # the corresponding species information.
    if (abbrev %in% spec_map$spec) {
      title_val <- "" #paste0("H. ", spec_map$Species[match(abbrev, spec_map$spec)])
    } else {
      # Leave the title empty if the species code is unknown.
      title_val <- ""
    }
    
  } else {
    # Stop execution if an unsupported colouring mode is supplied.    
    stop("Invalid value for color_by. Use 'species' or 'location'.")
  }
  
  # -----------------------------
  # 7. Add title to combined plot
  # -----------------------------
  # Annotate the combined heatmaps with the selected title.
  combined <- annotate_figure(
    combined,
    top = text_grob(title_val, color = "black", face = "bold", size = 20, x = unit(0, "lines"), vjust=0, hjust=0)#, fig.lab.pos = "top.left"
  )
  
  return(combined)

}


# ============================================================
# FUNCTION: discriminant_analysis()
# ============================================================
# Description:
#   Perform linear discriminant analysis (LDA) using PCA scores
#   to investigate phenotypic differentiation among groups.
#
#   Individuals with incomplete PCA scores or missing group
#   assignments are removed. Groups with fewer than the specified
#   minimum number of individuals are excluded before fitting
#   the LDA model.
#
# Arguments:
#   - pc_table  : Data frame containing PCA scores and a grouping
#                 variable.
#   - pcs       : Character vector specifying the PCA score columns
#                 used as explanatory variables. Defaults to
#                 PC1–PC15.
#   - group_col : Name of the column identifying the groups to
#                 discriminate. Defaults to "spec".
#   - min_n     : Minimum number of individuals required for a
#                 group to be retained. Defaults to 2.
#
# Returns:
#   A list containing:
#   - data   : Filtered data frame used to fit the LDA model,
#              including complete observations and retained groups.
#   - fit    : Fitted MASS::lda model.
#   - scores : Data frame containing the linear discriminant scores
#              for each individual and its corresponding group.
#
# Notes:
#   - Only the selected PCA score columns and grouping variable
#     are retained for the analysis.
#   - Individuals with missing values in any selected column are
#     removed.
#   - Groups with fewer than min_n individuals are excluded.
#   - At least two groups must remain after filtering.
#   - The number of discriminant axes is determined by the number
#     of retained groups and the dimensionality of the data.
#   - Requires: MASS
# ============================================================
discriminant_analysis <- function(
    pc_table,
    pcs = paste0("PC", 1:15),
    group_col = "spec",
    min_n = 2) {

  # -----------------------------
  # 1. Check required columns
  # -----------------------------
  req <- c(pcs, group_col)

  missing_cols <- setdiff(req, colnames(pc_table))

  if (length(missing_cols) > 0) {
    stop(
      "Missing columns in pc_table: ",
      paste(missing_cols, collapse = ", ")
    )
  }

  # -----------------------------
  # 2. Retain relevant columns
  # -----------------------------
  dat <- pc_table[, req, drop = FALSE]

  # Remove observations with missing values
  dat <- dat[complete.cases(dat), , drop = FALSE]

  # Convert grouping variable to factor
  dat[[group_col]] <- factor(dat[[group_col]])

  # -----------------------------
  # 3. Remove groups with insufficient sample size
  # -----------------------------
  group_counts <- table(dat[[group_col]])

  keep_groups <- names(
    group_counts[group_counts >= min_n]
  )

  dat <- dat[
    dat[[group_col]] %in% keep_groups,
    ,
    drop = FALSE
  ]

  # Remove unused factor levels
  dat[[group_col]] <- droplevels(dat[[group_col]])

  if (nlevels(dat[[group_col]]) < 2) {
    stop("Fewer than two groups remain after filtering.")
  }

  # -----------------------------
  # 4. Define LDA formula
  # -----------------------------
  lda_formula <- as.formula(
    paste(
      group_col,
      "~",
      paste(pcs, collapse = " + ")
    )
  )

  # -----------------------------
  # 5. Fit LDA model
  # -----------------------------
  lda_fit <- MASS::lda(
    formula = lda_formula,
    data = dat
  )

  # -----------------------------
  # 6. Calculate linear discriminant scores
  # -----------------------------
  lda_pred <- predict(lda_fit)

  scores <- as.data.frame(lda_pred$x)

  # Add group identity to the discriminant scores
  scores[[group_col]] <- dat[[group_col]]

  list(
    data = dat,
    fit = lda_fit,
    scores = scores
  )
}


# ============================================================
# FUNCTION: lda_plot()
# ============================================================
# Description:
#   Generate a linear discriminant analysis (LDA) scatter plot
#   using the same visual style as the PCA plots.
#
#   Individuals are displayed according to their linear
#   discriminant scores and coloured by either species or
#   geographic location. Arrows represent the correlations
#   between the original PCA variables and the discriminant axes,
#   highlighting the PCs most strongly associated with the
#   separation among groups.
#
#   The function automatically adapts the plot to the number of
#   discriminant axes available:
#   - One discriminant axis: individuals are displayed along LD1,
#     with a small vertical jitter for visual separation.
#   - Two discriminant axes: individuals are displayed along
#     LD1 and LD2.
#
# Arguments:
#   - da             : List returned by discriminant_analysis(),
#                      containing the LDA scores and filtered data.
#   - species_info   : Data frame containing species metadata.
#                      Expected columns include:
#                      'spec', 'Color', 'link' and 'Species'.
#   - geo_info       : Data frame containing geographic metadata.
#                      Expected columns include:
#                      'geo', 'Color' and 'Locations'.
#   - color_by       : Variable used to colour individuals.
#                      Either "species" or "location".
#                      Defaults to "species".
#   - dataset        : Dataset identifier used for plot labelling.
#                      Defaults to dat_name.
#   - extract_legend : Logical indicating whether the legend should
#                      be displayed at the bottom of the plot.
#                      Defaults to FALSE.
#   - legend_rows    : Number of rows used to arrange the legend.
#                      Defaults to 2.
#   - n_pcs          : Number of PCA variables with the highest
#                      contribution to the discriminant axes to
#                      display as arrows. Defaults to 3.
#
# Returns:
#   An annotated ggplot object containing:
#   - Individual LDA scores, coloured by the selected grouping
#     variable.
#   - Arrows representing the correlations between PCA scores
#     and the discriminant axes.
#   - Labels identifying the PCA variables represented by arrows.
#   - A title derived from the dataset identifier and metadata.
#   - An optional legend arranged according to legend_rows.
#
# Notes:
#   - The function expects da to contain both 'scores' and 'data',
#     as produced by discriminant_analysis().
#   - The number of rows in da$scores must match the number of rows
#     in da$data.
#   - PCA variables are identified using the names PC1–PC15.
#   - Correlations between PCA scores and discriminant scores are
#     calculated using pairwise complete observations.
#   - When two discriminant axes are available, PC contributions
#     are calculated as the Euclidean magnitude of their
#     correlations with LD1 and LD2.
#   - When only LD1 is available, the absolute correlation with
#     LD1 is used as the contribution measure.
#   - Only the n_pcs variables with the highest contribution are
#     displayed.
#   - Arrow lengths are scaled relative to the range of the
#     discriminant scores for plotting purposes.
#   - Species labels use image links and scientific names from
#     species_info. Geographic labels use Locations from geo_info.
#   - The plot title is determined using the global dat_name
#     variable and the corresponding metadata tables.
#   - Requires: dplyr, ggplot2, scales, ggtext, grid, ggpubr
# ============================================================
lda_plot <- function(
    da,
    species_info,
    geo_info,
    color_by = "species",
    dataset = dat_name,
    extract_legend = FALSE,
    legend_rows = 2,
    n_pcs = 3) {

  # -----------------------------
  # 1. Choose color/grouping mode
  # -----------------------------
  color_by <- match.arg(
    color_by,
    c("species", "location")
  )

  if (color_by == "species") {

    group_col <- "spec"
    info_table <- species_info

    color_map <- setNames(
      info_table$Color,
      info_table$spec
    )

    label_map <- setNames(
      paste0(
        "<img src='",
        info_table$link,
        "' width='90' /><br>*H. ",
        info_table$Species,
        "*"
      ),
      info_table$spec
    )

  } else {

    group_col <- "geo"
    info_table <- geo_info

    color_map <- setNames(
      info_table$Color,
      info_table$geo
    )

    label_map <- setNames(
      info_table$Locations,
      info_table$geo
    )
  }

  # -----------------------------
  # 2. Extract LDA scores
  # -----------------------------
  scores <- as.data.frame(da$scores)

  if (!"LD1" %in% colnames(scores)) {
    stop("LDA scores must contain LD1.")
  }

  has_LD2 <- "LD2" %in% colnames(scores)

  # -----------------------------
  # 3. Add metadata
  # -----------------------------
  if (nrow(scores) != nrow(da$data)) {
    stop(
      "Number of rows in da$scores does not match da$data."
    )
  }

  scores <- scores %>%
    mutate(
      spec = da$data$spec,
      geo = da$data$geo
    )

  if ("sample" %in% colnames(da$data)) {
    scores$sample <- da$data$sample
  }

  # -----------------------------
  # 4. Identify PC variables
  # -----------------------------
  pc_vars <- colnames(da$data)[
    colnames(da$data) %in% paste0("PC", 1:15)
  ]

  if (length(pc_vars) == 0) {
    stop("No PC variables found in da$data.")
  }

  # -----------------------------
  # 5. Calculate PC correlations
  # -----------------------------
  if (has_LD2) {

    cor_matrix <- cor(
      da$data[, pc_vars, drop = FALSE],
      scores[, c("LD1", "LD2"), drop = FALSE],
      use = "pairwise.complete.obs"
    )

    arrows <- data.frame(
      PC = rownames(cor_matrix),
      LD1 = cor_matrix[, "LD1"],
      LD2 = cor_matrix[, "LD2"],
      row.names = NULL
    )

    # Overall contribution to the LD1-LD2 plane
    arrows$contribution <- sqrt(
      arrows$LD1^2 +
      arrows$LD2^2
    )

  } else {

    cor_matrix <- cor(
      da$data[, pc_vars, drop = FALSE],
      scores[, "LD1", drop = FALSE],
      use = "pairwise.complete.obs"
    )

    arrows <- data.frame(
      PC = rownames(cor_matrix),
      LD1 = cor_matrix[, "LD1"],
      row.names = NULL
    )

    # With only two groups there is only LD1
    arrows$contribution <- abs(
      arrows$LD1
    )
  }
  
  # -----------------------------
  # 6. Keep only top 3 PCs
  # -----------------------------
  arrows <- arrows %>%
    arrange(desc(contribution)) %>%
    slice_head(n = n_pcs)

  # -----------------------------
  # 7A. TWO GROUPS: LD1 ONLY
  # -----------------------------
  if (!has_LD2) {

    # Add a small amount of vertical jitter purely for
    # visual separation of overlapping individuals.
    scores <- scores %>%
      mutate(
        plot_y = jitter(
          rep(0, nrow(.)),
          amount = 0.08
        )
      )
    
    x_range <- range(
      scores$LD1,
      na.rm = TRUE
    )

    x_width <- diff(x_range)

    if (x_width == 0) {
      x_width <- 1
    }

    # Scale PC arrows along LD1
    arrow_scale <- x_width * 0.30

    arrows <- arrows %>%
      mutate(
        x = 0,
        y = 0,
        xend = LD1 * arrow_scale,
        yend = 0
      )

    y_lim <- max(
      0.25,
      max(abs(scores$plot_y), na.rm = TRUE) * 2
    )

    p <- ggplot(
      scores,
      aes(
        x = LD1,
        y = plot_y,
        color = .data[[group_col]]
      )
    ) +

      # Individuals
      geom_point(
        size = 4,
        alpha = 1
      ) +

      # PC arrows
      geom_segment(
        data = arrows,
        aes(
          x = x,
          y = y,
          xend = xend,
          yend = yend
        ),
        inherit.aes = FALSE,
        arrow = arrow(
          length = unit(0.25, "cm")
        ),
        color = "black",
        linewidth = 0.8
      ) +

      geom_text(
        data = arrows,
        aes(
          x = xend,
          y = yend,
          label = PC
        ),
        inherit.aes = FALSE,
        color = "black",
        size = 5,
        fontface = "bold",
        nudge_x = 0.02 * x_width,
        nudge_y = 0.03
      ) +

      scale_color_manual(
        values = color_map,
        labels = label_map
      ) +

      scale_x_continuous(
        position = "bottom",
        labels = scales::unit_format(
          unit = "k",
          scale = 1e-3
        )
      ) +

      scale_y_continuous(
        limits = c(-y_lim, y_lim),
        breaks = NULL
      ) +

      labs(
        x = "LD1",
        y = NULL
      ) +

      theme(
        legend.position =
          if (extract_legend) "bottom" else "none",

        legend.box = "horizontal",

        legend.title = element_blank(),

        legend.text = element_markdown(
          size = 15
        ),

        panel.background = element_blank(),

        panel.border = element_rect(
          color = "black",
          fill = NA,
          linewidth = 1
        ),

        axis.text.x = element_text(
          size = 12
        ),

        axis.text.y = element_blank(),

        axis.title.x = element_text(
          size = 18
        ),

        axis.title.y = element_blank(),

        axis.ticks.y = element_blank(),

        plot.margin = margin(
          3, 3, 0, 0
        )
      ) +

      guides(
        color = guide_legend(
          nrow = legend_rows
        )
      )

  # -----------------------------
  # 7B. THREE OR MORE GROUPS: LD1 × LD2
  # -----------------------------
  } else {

    x_range <- range(
      scores$LD1,
      na.rm = TRUE
    )
    
    y_range <- range(
      scores$LD2,
      na.rm = TRUE
    )

    x_width <- diff(x_range)
    y_width <- diff(y_range)

    if (x_width == 0) x_width <- 1
    if (y_width == 0) {
      y_width <- 1
    }

    # Scale arrows
    arrow_scale <- min(
      x_width,
      y_width
    ) * 0.35

    arrows <- arrows %>%
      mutate(
        x = 0,
        y = 0,
        xend = LD1 * arrow_scale,
        yend = LD2 * arrow_scale
      )

    p <- ggplot(
      scores,
      aes(
        x = LD1,
        y = LD2,
        color = .data[[group_col]]
      )
    ) +

      # Individuals
      geom_point(
        size = 4,
        alpha = 1
      ) +

      # PC arrows
      geom_segment(
        data = arrows,
        aes(
          x = x,
          y = y,
          xend = xend,
          yend = yend
        ),
        inherit.aes = FALSE,
        arrow = arrow(
          length = unit(0.25, "cm")
        ),
        color = "black",
        linewidth = 0.8
      ) +

      geom_text(
        data = arrows,
        aes(
          x = xend,
          y = yend,
          label = PC
        ),
        inherit.aes = FALSE,
        color = "black",
        size = 5,
        fontface = "bold",
        nudge_x = 0.02 * x_width,
        nudge_y = 0.02 * y_width
      ) +

      scale_color_manual(
        values = color_map,
        labels = label_map
      ) +

      scale_x_continuous(
        position = "bottom",
        labels = scales::unit_format(
          unit = "k",
          scale = 1e-3
        )
      ) +

      scale_y_continuous(
        labels = scales::unit_format(
          unit = "k",
          scale = 1e-3
        )
      ) +

      labs(
        x = "LD1",
        y = "LD2"
      ) +

      theme(
        legend.position =
          if (extract_legend) "bottom" else "none",

        legend.box = "horizontal",

        legend.title = element_blank(),

        legend.text = element_markdown(
          size = 15
        ),

        panel.background = element_blank(),

        panel.border = element_rect(
          color = "black",
          fill = NA,
          linewidth = 1
        ),

        axis.text = element_text(
          size = 12
        ),

        axis.title = element_text(
          size = 18
        ),

        plot.margin = margin(
          3, 3, 0, 0
        )
      ) +

      guides(
        color = guide_legend(
          nrow = legend_rows
        )
      )
  }

  # -----------------------------
  # 8. Determine title
  # -----------------------------
  title_val <- ""

  print(dat_name)

  # Extract geographic/species code
  code <- sub("^lab_([a-z]+).*", "\\1", dat_name)

  print(code)

  if (color_by == "species") {

    if (dat_name != "all") {

      geo_match <- which(tolower(geo_info$geo) == tolower(code))

      if (length(geo_match) == 1) {

        title_val <- geo_info$Locations[geo_match]

        if (title_val == "Panama") {
          title_val <- "(e) Panama"
        } else if (title_val == "USVI") {
          title_val <- "(f) USVI"
        } else if (title_val == "Belize") {
          title_val <- "(d) Belize"
        } else if (title_val == "Florida Keys") {
          title_val <- "(c) Florida Keys"
        } else if (title_val == "Tobago") {
          title_val <- "(b) Tobago"
        } else if (title_val == "Mexico") {
          title_val <- "(a) Mexico"
        } else if (title_val == "Honduras") { 
          title_val <- "(c) Honduras"
        } else if (title_val == "Puerto Rico") { 
          title_val <- "(d) Puerto Rico"
        } else {
          title_val <- ""
        }

      } else {
        warning(
          "Could not uniquely match geographic code '",
          code,
          "' in geo_info$geo"
        )
        title_val <- ""
      }
    }

  } else if (color_by == "location") {

    if (dat_name != "all") {

      spec_match <- which(
        tolower(species_info$spec) == tolower(code)
      )

      if (length(spec_match) == 1) {

        title_val <- paste0(
          "H. ",
          species_info$Species[spec_match]
        )

        if (title_val == "H. puella") {
          title_val <- "(a) H. puella"
        } else if (title_val == "H. nigricans") {
          title_val <- "(b) H. nigricans"
        } else if (title_val == "H. unicolor") {
          title_val <- "(c) H. unicolor"
        } else if (title_val == "H. chlorurus") {
          title_val <- "(d) H. chlorurus"
        } else if (title_val == "H. aberrans") {
          title_val <- "(e) H. aberrans"
        } else if (title_val == "H. indigo") {
          title_val <- "(f) H. indigo"
        } else {
          title_val <- ""
        }

      } else {
        warning(
          "Could not uniquely match species code '",
          code,
          "' in species_info$spec"
        )
        title_val <- ""
      }
    }

  } else {
    title_val <- ""
  }

  print(title_val)

  # -----------------------------
  # 9. Return plot
  # -----------------------------
  if (color_by == "species") {
    p_annot <- annotate_figure(
      p,
      top = text_grob(title_val, color = "black", face = "bold", size = 20, x = unit(0, "lines"), vjust=0, hjust=0)#, fig.lab.pos = "top.left"
    )
  } else if (color_by == "location") {
      p_annot <- annotate_figure(
      p,
      top = text_grob(title_val, color = "black", face = "bold.italic", size = 20, x = unit(0, "lines"), vjust=0, hjust=0)#, fig.lab.pos = "top.left"
    )
  } else {
    p_annot <- annotate_figure(
      p,
      top = text_grob("   ",color = "black", face = "bold.italic", size = 20, x = unit(0, "lines"), vjust=0, hjust=0)
    )
  }
    
  return(p_annot)
}


# ============================================================
# FUNCTION: pca_analysis()
# ============================================================
# Description:
#   Perform Principal Component Analysis (PCA) on genotype
#   data using SmartSNP. Extract sample coordinates and
#   eigenvalues, and associate each sample with its species
#   and geographic location.
#
# Arguments:
#   gtfile:
#     Path to the PLINK .traw genotype file used as input
#     for the PCA.
#
#   samplefile:
#     Path to a text file containing sample names,
#     with one sample per line.
#
#   color_by:
#     Defines the grouping variable used for PCA:
#     "species" groups samples by species,
#     while "location" groups samples by geographic location.
#
# Returns:
#   A list containing two elements:
#     $eigen:
#       Data frame containing PCA sample coordinates,
#       species codes, geographic codes and sample names.
#
#     $var:
#       Data frame containing the proportion of variance
#       explained by each principal component.
#
# Notes:
#   Species and geographic codes are extracted directly
#   from sample names:
#     - Last three characters: geographic code.
#     - Characters -5 to -3: species code.
#
#   The function checks that the selected grouping variable
#   contains at least two distinct groups before running PCA.
#
#   PCA is performed using the smart_pca() function with
#   six principal components and missing values set to NA.
#
#   Variance explained is converted from percentages to
#   proportions (0-1).
# ============================================================
pca_analysis <- function(gtfile, samplefile, color_by) {

  # -----------------------------
  # 1. Define grouping mode
  # -----------------------------
  # Determine whether samples should be grouped by species
  # or geographic location.
  speciesMODE <- color_by == "species"
    
  # -----------------------------
  # 2. Load sample information
  # -----------------------------
  # Read sample names and extract the corresponding
  # species and geographic codes.
  allsamples <- readLines(samplefile)

  geo  <- substr(allsamples, nchar(allsamples) - 2, nchar(allsamples))
  spec <- substr(allsamples, nchar(allsamples) - 5, nchar(allsamples) - 3)

  # -----------------------------
  # 3. Check grouping information
  # -----------------------------
  # Ensure that the selected grouping variable contains
  # at least two distinct groups before performing PCA.
  if (speciesMODE) {
      if(length(unique(spec)) <= 1) {
          message("Not enough different samples")
          quit(save = "no", status = 1)
      }
  } else {
      if(length(unique(geo)) <= 1) {
          message("Not enough different samples")
          quit(save = "no", status = 1)
      }
  }

  # -----------------------------
  # 4. Run SmartPCA
  # -----------------------------
  # Perform PCA using SmartSNP, assigning samples to groups
  # according to the selected species or geographic mode.
  # Six principal components are calculated.
  sm.pca <- smart_pca(
      snp_data = gtfile,
      sample_group = if (speciesMODE) spec else geo,
      missing_value = NA,
      pc_axes = 6
  )
    
  # -----------------------------
  # 5. Extract PCA results
  # -----------------------------
  # Extract sample coordinates and eigenvalues from
  # the SmartSNP PCA output.
  pca_coords <- sm.pca$pca.sample_coordinates
  var_explained <- sm.pca$pca.eigenvalues
  # print(head(pca_coords))
  # print(head(var_explained))


  # -----------------------------
  # 6. Annotate sample coordinates
  # -----------------------------
  # Add species codes, geographic codes and original
  # sample names to the PCA coordinates.
  pca_coords$spec   <- spec
  pca_coords$geo    <- geo
  pca_coords$sample <- allsamples
  print(head(pca_coords))    

  # -----------------------------
  # 7. Format variance explained
  # -----------------------------
  # Extract the variance explained for each PC and
  # convert percentages to proportions (0-1).
  var_explained <- as.numeric(var_explained["variance explained", ])
  var_explained <- var_explained / 100

  # Store variance explained in a data frame.
  # Row names correspond to PC indices, starting at zero.
  table <- data.frame(X0 = var_explained)
  rownames(table) <- 0:(length(var_explained)-1)

  return(list(eigen = pca_coords, var = table))
}


# ============================================================
# FUNCTION: pca_plot_all()
# ============================================================
# Description:
#   Generate a PCA scatter plot for the complete dataset.
#   Samples are coloured according to species and displayed
#   using different point shapes to distinguish the focal
#   geographic group (Panama) from all other locations.
#
# Arguments:
#   pca_data:
#     Data frame containing PCA sample coordinates.
#     Must include PC coordinates, sample names, species
#     codes (spec) and geographic codes (geo).
#
#   pc_first:
#     Name of the principal component plotted on the x-axis
#     (e.g. "PC1").
#
#   pc_second:
#     Name of the principal component plotted on the y-axis
#     (e.g. "PC2").
#
#   species_info:
#     Data frame containing species metadata.
#     Must include the columns "spec", "Color", "link"
#     and "Species".
#
#   variance:
#     Data frame containing the proportion of variance
#     explained by each principal component.
#     Must include the column "X0", as returned by
#     pca_analysis().
#
# Returns:
#   A ggplot object representing the PCA scatter plot,
#   with species-specific colours, custom legend labels
#   including species logos, and geographic group shapes.
#
# Notes:
#   Samples belonging to the geographic group "boc"
#   (Panama) are displayed using star-shaped points,
#   while all other samples are displayed using circles.
#
#   Species colours are defined using the Color column
#   of species_info.
#
#   Species legend labels include the corresponding logo
#   and italicised species name, using HTML formatting.
#
#   The variance explained by each plotted PC is displayed
#   in the corresponding axis title as a percentage.
#
#   For PC1, PC3 and PC5, legend text and point symbols
#   are hidden to allow the legend to be displayed separately.
# ============================================================
pca_plot_all <- function(pca_data, pc_first, pc_second, species_info, variance) {

  # -----------------------------
  # 1. Define geographic groups
  # -----------------------------
  # Identify samples from Panama (boc) and distinguish
  # them from samples belonging to all other locations.  
  pca_data$boc <- factor(ifelse(pca_data$geo == "boc", "Panama", "other"),
                          levels = c("Panama", "other"))

  # -----------------------------
  # 2. Define species colours and labels
  # -----------------------------
  # Use species as the grouping variable for point colours.
  # Create named vectors associating each species with
  # its corresponding colour and formatted legend label.  
  group_col <- "spec"
  info_table <- species_info
  color_map <- setNames(info_table$Color, info_table$spec)
  label_map <- setNames(
      paste0("<img src='", info_table$link, "' width='70' /><br>*H. ", info_table$Species, "*"),
      info_table$spec
  )

  # -----------------------------
  # 3. Build PCA plot
  # -----------------------------
  # Plot sample coordinates for the two selected PCs.
  # Colours represent species, while point shapes distinguish
  # Panama samples from samples belonging to other locations.
    p <- ggplot(pca_data, aes(x = .data[[pc_first]], y = .data[[pc_second]])) +
      geom_point(aes(color = .data[[group_col]], shape = boc), size = 5, alpha = 0.8) +
      # Apply species-specific colours and logo-based legend labels.      
      scale_color_manual(
        values = color_map,
        labels = label_map,
        limits = names(color_map),
        breaks = names(color_map),
        drop = FALSE
        ) +
      # Use stars for Panama samples and circles for all other samples.        
      scale_shape_manual(
        values = c(Panama = 8, other = 19),
        limits = c("Panama", "other"),
        breaks = c("Panama", "other"),
        drop = FALSE
        ) +
      theme(
      legend.position = "right",
      legend.box = "vertical",
      legend.text = if (pc_first %in% c("PC1", "PC3", "PC5")) element_blank() else element_markdown(size = 12),
      legend.title = element_blank(),
      panel.background = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, size = 1),
      axis.text = element_text(size = 15),
      axis.title = element_text(size = 20),
      plot.margin = margin(0,0,3,0)
      ) +
      labs(
      x = paste0(pc_first, ", variance = ", format(round(variance$X0[as.numeric(str_sub(pc_first, 3, -1))] * 100, 1), nsmall = 1), " %"),
      y = paste0(pc_second, ", variance = ", format(round(variance$X0[as.numeric(str_sub(pc_second, 3, -1))] * 100, 1), nsmall = 1), " %")
      ) +
      guides(
      color = guide_legend(ncol = 1, byrow = TRUE, override.aes = if (pc_first %in% c("PC1", "PC3", "PC5")) list(alpha = 0, size = 1) else list()),
      shape = guide_legend(ncol = 1, override.aes = if (pc_first %in% c("PC1", "PC3", "PC5")) list(alpha = 0, size = 1) else list())
      )

    return(p)

}


# ============================================================
# FUNCTION: plot_pairwise_metric()
# ============================================================
# Description:
#   Generate a combined plot showing the distribution of a
#   selected pairwise genetic differentiation metric between
#   species sampled at the same geographic location.
#
#   Each boxplot represents a species pair within a geographic
#   location. Species pairs are ordered according to their
#   mean metric values across locations.
#
#   Additional panels display species colour strips identifying
#   the two species in each comparison, together with separate
#   legends for species and geographic locations.
#
# Arguments:
#   df:
#     Data frame containing pairwise genetic differentiation
#     estimates.
#     Expected columns include pop1, pop2 and the selected
#     metric column.
#
#   metric:
#     Name of the column containing the pairwise metric
#     to be plotted.
#
#   xlab:
#     X-axis label argument. Retained in the function
#     definition but not currently used in the plot.
#
#   location_levels:
#     Character vector specifying the geographic locations
#     to include and their order in the location legend
#     (default: c("bel", "boc", "hon", "pri", "arc",
#                 "gun", "flk", "qui", "bar")).
#
#   location_colors:
#     Named vector defining the colours assigned to each
#     geographic location.
#
#   species_colors:
#     Named vector defining the colours assigned to each
#     species.
#
#   species_meta:
#     Data frame containing species metadata.
#     Expected columns include:
#       - spec: Species identifier.
#       - link: Path or URL to the species image.
#       - Species: Species name used in the legend.
#
# Returns:
#   A combined ggplot object containing:
#     - Pairwise metric boxplots.
#     - Species identification colour strips.
#     - Species legend with images and scientific names.
#     - Geographic location legend.
#
# Notes:
#   Only comparisons between different species sampled at
#   the same geographic location are retained.
#
#   Species identifiers and geographic location codes are
#   extracted from pop1 and pop2 using their character
#   positions.
#
#   Species pairs are standardised alphabetically to ensure
#   that each comparison has a consistent representation.
#
#   Species pairs are ordered according to their mean metric
#   value across geographic locations.
#
#   Geographic location names are obtained from the global
#   geo_table object, which must contain geo and Locations
#   columns.
#
#   Species legend labels use HTML image references and
#   Markdown formatting through ggtext.
#
#   Requires dplyr, tidyr, ggplot2, cowplot and ggtext.
# ============================================================
plot_pairwise_metric <- function(
  df,
  metric,
  xlab,
  location_levels = c(
    "bel", "boc", "hon", "pri", "arc",
    "gun", "flk", "qui", "bar"
  ),
  location_colors,
  species_colors,
  species_meta) {

  # -----------------------------
  # 1. Inspect input data
  # -----------------------------
  # Display the input data and the number of pairwise comparisons.
  print("ENTERED plot_pairwise_metric")
  print("Rows:")
  print(nrow(df))

  # -----------------------------
  # 2. Prepare species legend labels
  # -----------------------------
  # Create HTML and Markdown labels containing species images
  # and their corresponding scientific names.
  species_labels <- setNames(
    paste0("<img src='", species_meta$link, "' width='90' /><br>*H. ", species_meta$Species, "*"),
    species_meta$spec
  )

  # -----------------------------
  # 3. Extract species and geographic locations
  # -----------------------------
  # Extract species identifiers and geographic location codes
  # from the population identifiers in pop1 and pop2.
  # Retain only comparisons between different species sampled
  # at the same geographic location.
  df <- df %>%
    mutate(
      location1 = substr(pop1, 4, 6),
      location2 = substr(pop2, 4, 6),
      species1 = substr(pop1, 1, 3),
      species2 = substr(pop2, 1, 3)
    ) %>%
    filter(
      location1 == location2,
      species1 != species2
    ) %>%
    mutate(
      location = location1,
      pair = ifelse(
        species1 < species2,
        paste(species1, species2, sep = " - "),
        paste(species2, species1, sep = " - ")
      ),
      location_name = geo_table$Locations[
        match(
          as.character(location),
          geo_table$geo
        )
      ]
    ) %>%
    filter(
      location %in% location_levels
    )

  # Display the number of comparisons retained after filtering.
  print("After filtering:")
  print(nrow(df))
  print(head(df))

  # -----------------------------
  # 4. Create species pair and location labels
  # -----------------------------
  # Combine species pair identifiers and geographic location
  # names to create unique comparison labels.
  df <- df %>%
    mutate(
      pair_location = paste( pair, location_name, sep = " | " )
    )

  # -----------------------------
  # 5. Order species pairs by mean metric
  # -----------------------------
  # Calculate the mean value of the selected metric for each
  # species pair and geographic location combination.
  # Order comparisons according to their mean metric values.
  pair_location_order <- df %>%
    group_by(pair_location) %>%
    summarise(
      mean_metric = mean(
        .data[[metric]],
        na.rm = TRUE
      ),
      .groups = "drop"
    ) %>%
    arrange(mean_metric) %>%
    pull(pair_location)

  # Convert comparison labels into an ordered factor to ensure
  # consistent ordering across all plot components.
  df <- df %>%
    mutate(
      pair_location = factor(
        pair_location,
        levels = pair_location_order
      )
    )

  # -----------------------------
  # 6. Prepare species identification strips
  # -----------------------------
  # Create a data frame identifying the two species associated
  # with each pairwise comparison.
  # Standardise species ordering and reshape the data so that
  # each species occupies a separate identification strip.
  strip_df <- df %>%
    transmute(
      pair_location,
      species1 = pmin(species1, species2),
      species2 = pmax(species1, species2)
    ) %>%
    distinct() %>%
    tidyr::pivot_longer(
      cols = c(species1, species2),
      names_to = "species_row",
      values_to = "species"
    ) %>%
    mutate(
      species_row = factor(
        species_row,
        levels = c("species1", "species2"),
        labels = c("Species 1", "Species 2")
      )
    )

  # -----------------------------
  # 7. Build main pairwise metric plot
  # -----------------------------
  # Display the distribution of the selected metric for each
  # species pair and geographic location.
  # Boxplots show the distribution of values, while white
  # diamond-shaped points indicate the mean.
  final_plot <- ggplot(
      df,
      aes(
        x = pair_location,
        y = .data[[metric]],
        fill = location
      )
    ) +
    geom_boxplot(
      aes(group = pair_location),
      width = 0.75,
      outlier.shape = NA,
      colour = "black",
      linewidth = 0.2
    ) +
    stat_summary(
      aes(group = pair_location),
      fun = mean,
      geom = "point",
      shape = 23,
      size = 1.5,
      fill = "white",
      colour = "black"
    ) +
    # Assign geographic location colours and corresponding names.    
    scale_fill_manual(
      values = location_colors,
      breaks = location_levels,
      labels = geo_table$Locations[
        match(
          location_levels,
          geo_table$geo
        )
      ],
      drop = FALSE,
      name = NULL
    ) +
    # Retain the established species pair ordering on the x-axis.    
    scale_x_discrete(
      limits = pair_location_order,
      labels = function(x) sub(" \\| .*", "", x),
      expand = expansion(add = 0.6)
    ) +
    scale_y_continuous(
      limits = c(-0.22, 0.5),
      breaks = seq(-0.2, 0.4, by = 0.2),
      expand = c(0, 0)
    ) +
    labs(
      x = NULL,
      y = expression(F[ST]),
      fill = NULL
    ) +
    theme_minimal() +
    theme(
      legend.position = "none",
      legend.justification = "center",
      legend.box = "horizontal",
      legend.box.margin = margin(t = 5, b = 0),
      legend.key = element_blank(),
      legend.key.height = unit(1.2, "cm"),
      legend.text = element_text(size = 30),
      legend.spacing.x = unit(0.3, "cm"),
      legend.background = element_rect(
        colour = "black",
        fill = "white",
        linewidth = 0.3
      ),
      legend.margin = margin(t = 2, b = 2),
      # axis.text.x = element_text(
      #   size = 11,
      #   angle = 60,
      #   hjust = 1
      # ),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.y = element_text(
        size = 20
      ),
      axis.title.y = element_text(
        size = 40
      ),
      plot.margin = margin(
        5, 5, 5, 5
      )
    ) +
    guides(
      fill = guide_legend(
        nrow = 2,
        byrow = TRUE,
        keywidth = unit(1, "null")
      )
    )

  # -----------------------------
  # 8. Build geographic location legend
  # -----------------------------
  # Create a separate plot containing the geographic location
  # legend, allowing it to be displayed independently of the
  # main pairwise metric plot.
  location_legend_plot <- ggplot(
      df,
      aes(x = pair_location, y = .data[[metric]], fill = location)
    ) +
    geom_boxplot(
      outlier.shape = NA,
      alpha = 0,
      colour = NA,
    ) +
    scale_fill_manual(
      values = location_colors,
      breaks = location_levels,
      labels = geo_table$Locations[
        match(location_levels, geo_table$geo)
      ],
      drop = FALSE,
      name = NULL
    ) +
    guides(
      fill = guide_legend(
        nrow = 2,
        byrow = TRUE,
        keywidth = unit(1, "null"),
        override.aes = list(alpha = 1, colour = "black")
      )
    ) +
    theme_void() +
    theme(
      legend.position = "bottom",
      legend.text = element_text(size = 30),
      legend.key.height = unit(1.2, "cm"),
      legend.key.width = unit(1, "cm"),
      legend.background = element_rect(
        colour = "black",
        fill = "white",
        linewidth = 0.3
      ),
      legend.margin = margin(
        t = 5, r = 20, b = 5, l = 20
      ),
      legend.spacing.x = unit(0.15, "cm")
    )

  # -----------------------------
  # 9. Build species identification colour strips
  # -----------------------------
  # Define a helper function to generate a colour strip
  # corresponding to one of the two species in each comparison.
  make_species_strip <- function(row_label) {

    # Display the species associated with each comparison
    # using coloured tiles.
    ggplot(
      strip_df %>% filter(species_row == row_label),
      aes(
        x = pair_location,
        y = 1,
        fill = species
      )
    ) +
      geom_tile(
        width = 0.75,
        height = 0.5,
        colour = "transparent",
        linewidth = 0.2
      ) +
      # Assign species colours and image-based legend labels.      
      scale_fill_manual(
        values = species_colors,
        labels = species_labels,
        name = NULL,
        breaks = species_meta$spec
      ) +
      scale_x_discrete(
        limits = pair_location_order,
        expand = expansion(add = 0.6)
      ) +
      scale_y_continuous(
        limits = c(0.5, 1.5),
        expand = c(0, 0)
      ) +
      labs(y = expression(F[ST])) +
      theme_minimal() +
      theme(
        axis.title.y = element_text(
          size = 30,
          colour = "transparent"
        ),
        axis.text.y = element_text(
          size = 20,
          colour = "transparent"
        ),
        axis.ticks.y = element_blank(),
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        panel.grid = element_blank(),
        plot.margin = margin(0, 5, 0, 5),
        legend.position = "bottom",
        legend.text = element_markdown(size = 18),
        legend.key.size = unit(1, "cm"),
        legend.key.height = unit(0.2, "cm"),
        legend.spacing.x = unit(0.2, "cm"),
        legend.box = "horizontal",
        legend.justification = "center",
        legend.box.just = "center"
      ) +
      guides(
        fill = guide_legend(
          nrow = 2,
          byrow = TRUE,
          keywidth = unit(1, "null")
        )
      )
  }

  # -----------------------------
  # 10. Build species legend
  # -----------------------------
  # Create a separate plot to display all species included
  # in the pairwise comparisons, using the corresponding
  # species colours and image-based labels.
  species_legend_plot <- ggplot(
      strip_df,
      aes(x = pair_location, y = 1, colour = species)
    ) +
    geom_point(
      shape = 16,
      alpha = 0
    ) +
    scale_colour_manual(
      values = species_colors,
      labels = species_labels,
      breaks = species_meta$spec,
      name = NULL
    ) +
    guides(
      colour = guide_legend(
        nrow = 2,
        byrow = TRUE,
        keywidth = unit(1, "null"),
        override.aes = list(
          alpha = 1,
          shape = 16,
          size = 14
        )
      )
    ) +
    theme_void() +
    theme(
      legend.position = "bottom",
      legend.text = element_markdown(size = 17),
      legend.key.height = unit(0.2, "cm"),
      legend.key.width = unit(1, "cm"),
      legend.spacing.x = unit(0.2, "cm"),
      legend.justification = "center",
      legend.box.just = "center"
    )

  # Generate the upper and lower species identification strips.
  # Remove their individual legends because the species legend
  # is displayed separately.
  species_strip_top <- make_species_strip("Species 1") + theme(legend.position = "none", plot.margin = margin(0, 5, 0, 5))
  species_strip_bottom <- make_species_strip("Species 2") + theme(legend.position = "none", plot.margin = margin(0, 5, 5, 5))

  # -----------------------------
  # 11. Combine plot components
  # -----------------------------
  # Align the main plot, species identification strips and
  # separate legends vertically to ensure consistent positioning.
  aligned_plots <- cowplot::align_plots(
    final_plot,
    species_strip_top,
    species_strip_bottom,
    species_legend_plot,
    location_legend_plot,
    align = "v",
    axis = "lr"
  )

  # Combine all aligned components into a single figure.
  # Relative heights control the space allocated to each panel.
  final_combined <- cowplot::plot_grid(
    plotlist = aligned_plots,
    ncol = 1,
    rel_heights = c(1, 0.10, 0.10, 0.5, 0.3)
  )

  return(final_combined)
}


# ============================================================
# FUNCTION: read_ld_file()
# ============================================================
# Description:
#   Read a pairwise linkage disequilibrium (LD) file and
#   extract r² values for a given dataset.
#
#   The r² values are extracted from the last column of
#   the input file and labelled with the corresponding
#   dataset name.
#
# Arguments:
#   file:
#     Path to the pairwise LD file.
#
#   label:
#     Name used to identify the dataset.
#
# Returns:
#   A data frame containing r² values and their corresponding
#   dataset label.
#
# Notes:
#   Assumes that the last column of the input file contains
#   the pairwise r² values.
#
#   Requires fread() from data.table.
# ============================================================
read_ld_file <- function(file, label) {
  dt <- fread(file)

  # Extract r² values from the last column.  
  r2 <- dt[[ncol(dt)]]
  
  data.frame(
    r2 = r2,
    dataset = label
  )
}


# ============================================================
# FUNCTION: read_global_ld()
# ============================================================
# Description:
#   Read a global LD matrix and extract r² values from
#   its upper triangle.
#
#   Only the upper triangle is retained to avoid including
#   duplicated pairwise comparisons.
#
# Arguments:
#   file:
#     Path to the global LD matrix file.
#
#   label:
#     Name used to identify the dataset (default: "global").
#
# Returns:
#   A data frame containing r² values and their corresponding
#   dataset label.
#
# Notes:
#   Assumes that the input file contains a square LD matrix.
#
#   Requires fread() from data.table.
# ============================================================
read_global_ld <- function(file, label = "global") {
  mat <- as.matrix(fread(file))

  # Extract r² values from the upper triangle of the matrix.  
  r2 <- mat[upper.tri(mat)]
  
  data.frame(
    r2 = r2,
    dataset = label
  )
}


# ============================================================
# FUNCTION: pairwise_comparisons()
# ============================================================
# Description:
#   Generate all possible pairwise comparisons between
#   groups in a data frame.
#
# Arguments:
#   df:
#     Data frame containing the groups to compare.
#
#   grp:
#     Name of the column containing group identifiers.
#
# Returns:
#   A list containing all possible pairs of group comparisons.
#
# Notes:
#   Duplicate group values are removed before generating
#   comparisons.
#
#   Requires combn() from the utils package.
# ============================================================
pairwise_comparisons <- function(df, grp) {
  combn(unique(as.character(df[[grp]])), 2, simplify = FALSE)
}  


# ============================================================
# FUNCTION: build_ld_plot()
# ============================================================
# Description:
#   Generate a boxplot comparing linkage disequilibrium (LD)
#   levels across genome-wide and selected linkage group
#   comparisons for a given dataset.
#
#   Pairwise and global r² values are combined into a single
#   data frame and displayed as boxplots. Mean r² values are
#   indicated by white diamonds, while the expected LD level
#   under random association is shown as a dashed red line.
#
# Arguments:
#   ds:
#     Dataset or geographic code used to identify the LD files.
#
#   location_colors:
#     Named vector of colours assigned to each geographic
#     dataset. Defaults to the predefined location_colors object.
#
# Returns:
#   A ggplot object comparing LD distributions across
#   genome-wide and selected linkage group pairs.
#
# Notes:
#   The expected LD level is calculated as 1 / (2 * n),
#   where n is the number of samples in the dataset.
#
#   The y-axis limits are adjusted depending on whether
#   the dataset corresponds to the combined dataset ("all")
#   or an individual location.
#
#   Full location names are retrieved from geo_table.
#
#   Requires read_global_ld(), read_ld_file(), ggplot2
#   and scales.
# ============================================================
build_ld_plot <- function(
  ds,
  location_colors = location_colors) {

  # -----------------------------
  # 1. Retrieve sample size and expected LD
  # -----------------------------
  # Count the number of samples and calculate the expected
  # LD level under random association.
  message("Processing:    ", ds)

  n <- nrow(read.table(
    file.path(base_path, "/2_popgen/ld/", paste0(ds, "_global.nosex")),
    header = F
  ))

  expected_ld <- 1 / (2 * n)

  message("Number of samples:    ", n)

  # -----------------------------
  # 2. Define LD input files
  # -----------------------------
  # Set paths to the global LD matrix and pairwise LD files.  
  files <- list(
    global = file.path(base_path, "/2_popgen/ld/", paste0(ds, "_global.ld")),
    LG04_LG12_1 = file.path(base_path, "/2_popgen/ld/", paste0(ds, ".LG04_LG12_1.ld")),
    LG04_LG12_2 = file.path(base_path, "/2_popgen/ld/", paste0(ds, ".LG04_LG12_2.ld")),
    LG12_1_LG12_2 = file.path(base_path, "/2_popgen/ld/", paste0(ds, ".LG12_1_LG12_2.ld"))
  )
  
  # -----------------------------
  # 3. Read and combine LD values
  # -----------------------------
  # Extract global and pairwise r² values and combine them
  # into a single data frame.
  df_global <- read_global_ld(files$global, "global")
  df_1      <- read_ld_file(files$LG04_LG12_1, "LG04_LG12_1")
  df_2      <- read_ld_file(files$LG04_LG12_2, "LG04_LG12_2")
  df_3      <- read_ld_file(files$LG12_1_LG12_2, "LG12_1_LG12_2")
  
  df_all <- rbind(df_global, df_1, df_2, df_3)

  # -----------------------------
  # 4. Prepare location labels and plot settings
  # -----------------------------
  # Retrieve the full geographic name and assign a title
  # only to selected individual locations.
  location_name <- geo_table$Locations[match(ds, geo_table$geo)]
  
  # Conditional title
  title_text <- if (ds %in% c("bel", "boc", "hon", "pri")) {
    location_name
  } else {
    ""
  }

  # Adjust y-axis limits for the combined dataset.
  y_limits <- if (ds == "all") {
    c(0, 0.05)
  } else {
    c(0, 0.12)
  }

  # -----------------------------
  # 5. Build LD comparison plot
  # -----------------------------
  # Display LD distributions, mean values and expected LD.
  ggplot(
    df_all,
    aes(x = dataset, y = r2, group = dataset)
  ) +
  geom_boxplot(
    fill = location_colors[ds],
    colour = "black",
    outlier.shape = NA,
    linewidth = 0.2
  ) +
  # Indicate mean r² values using white diamonds.
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 23,
    size = 6,
    fill = "white",
    colour = "black"
  ) +
  # Show the expected LD level as a dashed red line.  
  geom_hline(
    yintercept = expected_ld,
    colour = "red",
    linetype = "dashed",
    linewidth = 1
  ) +
  # Add pairwise statistical comparisons if required.
  # stat_compare_means(
  #   comparisons = pairwise_comparisons(df_all, "dataset"),
  #   label = "p.signif",
  #   size = 4,
  #   color = "grey",
  #   bracket.size = 0.3,
  #   tip.length = 0.005,
  #   label.y = seq(0.050, 0.08, length.out = length(pairwise_comparisons(df_all, "dataset")))
  # ) +
  scale_x_discrete(
    labels = c(
      "global" = "Genome-wide",
      "LG04_LG12_1" = "LG04\nLG12_1",
      "LG04_LG12_2" = "LG04\nLG12_2",
      "LG12_1_LG12_2" = "LG12_1\nLG12_2"
    )
  ) +
  scale_y_continuous(
    labels = scales::label_number(accuracy = 0.01)
  ) +
  coord_cartesian(ylim = y_limits) +    
  labs(
      x = NULL,
      y = expression(r^2),
      title = title_text
  ) +
  theme_classic() +
  theme(
      legend.position = "none",
      axis.text.x = element_text(
        size = 20,
        angle = 0,
      ),
      axis.text.y = element_text(
        size = 20
      ),
      axis.title.y = element_text(
        size = 30
      ),
      plot.title = element_text(
        size = 30,
        face = "bold",
        colour = "black"
      )
    )


}


# ============================================================
# FUNCTION: create_ld_summary_table()
# ============================================================
# Description:
#   Generate a LaTeX table summarising linkage disequilibrium (LD)
#   statistics across a list of datasets.
#
#   For each dataset, the function reads four LD comparison files:
#     - Global genome
#     - LG04 vs LG12_1
#     - LG04 vs LG12_2
#     - LG12_1 vs LG12_2
#
#   It calculates the mean, median and interquartile range (IQR)
#   of r2 for each dataset and comparison, formats the dataset
#   names and comparison order, and writes the resulting table
#   as a LaTeX file.
#
# Arguments:
#   - datasets    : Character vector containing the dataset
#                   identifiers to process.
#   - output_file : Name of the output LaTeX file.
#                   Defaults to "TableS6.tex".
#
# Returns:
#   An invisible data frame containing the LD summary statistics
#   with the following columns:
#     - Dataset    : Formatted dataset or geographic location name.
#     - Comparison : LD comparison being summarised.
#     - Mean       : Mean r2 value.
#     - Median     : Median r2 value.
#     - IQR        : Interquartile range of r2 values.
#
#   The LaTeX table is written to:
#     file.path(figure_path, output_file)
#
# Notes:
#   - LD files are expected under:
#       base_path/2_popgen/ld/
#   - The global comparison is read using read_global_ld().
#     The three linkage-group comparisons are read using
#     read_ld_file().
#   - Summary statistics are calculated from the r2 column,
#     excluding missing values.
#   - Dataset identifiers matching "all" are labelled "All".
#   - Geographic dataset identifiers matching geo_table$geo
#     are replaced with their corresponding geo_table$Locations.
#   - Comparison rows are ordered as Global, LG04 vs LG12_1,
#     LG04 vs LG12_2, and LG12_1 vs LG12_2.
#   - Statistics are rounded to four decimal places.
#   - Requires: dplyr, knitr.
#   - Depends on: read_global_ld(), read_ld_file(),
#     base_path, figure_path, and geo_table.
# ============================================================
create_ld_summary_table <- function(
  datasets,
  output_file = "TableS6.tex") {

  # -----------------------------
  # 1. Function to read LD data for one dataset
  # -----------------------------
  read_ld_dataset <- function(ds) {

    message("Processing LD: ", ds)

    # Define paths to the four LD comparison files
    files <- list(
      global = file.path(
        base_path,
        "2_popgen",
        "ld",
        paste0(ds, "_global.ld")
      ),

      LG04_LG12_1 = file.path(
        base_path,
        "2_popgen",
        "ld",
        paste0(ds, ".LG04_LG12_1.ld")
      ),

      LG04_LG12_2 = file.path(
        base_path,
        "2_popgen",
        "ld",
        paste0(ds, ".LG04_LG12_2.ld")
      ),

      LG12_1_LG12_2 = file.path(
        base_path,
        "2_popgen",
        "ld",
        paste0(ds, ".LG12_1_LG12_2.ld")
      )
    )

    # Read and combine the four LD comparisons
    rbind(
      read_global_ld(
        files$global,
        "Global"
      ),

      read_ld_file(
        files$LG04_LG12_1,
        "LG04 vs LG12_1"
      ),

      read_ld_file(
        files$LG04_LG12_2,
        "LG04 vs LG12_2"
      ),

      read_ld_file(
        files$LG12_1_LG12_2,
        "LG12_1 vs LG12_2"
      )
    ) %>%
      mutate(
        dataset_id = ds
      )
  }

  # -----------------------------
  # 2. Read and combine all requested datasets
  # -----------------------------
  # Apply the dataset-reading function to each identifier,
  # then combine the resulting LD tables into one data frame
  ld_data <- lapply(
    datasets,
    read_ld_dataset
  ) %>%
    bind_rows()

  # -----------------------------
  # 3. Calculate LD summary statistics
  # -----------------------------
  # Calculate mean, median and IQR of r2 for each dataset
  # and LD comparison, ignoring missing values
  table <- ld_data %>%
    group_by(
      dataset_id,
      dataset
    ) %>%
    summarise(
      Mean = mean(r2, na.rm = TRUE),
      Median = median(r2, na.rm = TRUE),
      IQR = IQR(r2, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    rename(
      Dataset = dataset_id,
      Comparison = dataset
    )

  # -----------------------------
  # 4. Format dataset names
  # -----------------------------
  # Replace the "all" identifier with "All".
  # For geographic identifiers, use the corresponding
  # location name from geo_table.
  table <- table %>%
    mutate(
      Dataset = case_when(

        Dataset == "all" ~ "All",

        Dataset %in% geo_table$geo ~
          geo_table$Locations[
            match(Dataset, geo_table$geo)
          ],

        TRUE ~ Dataset
      )
    )

  # -----------------------------
  # 5. Set comparison and dataset ordering
  # -----------------------------
  # Define the desired order of LD comparisons
  comparison_order <- c(
    "Global",
    "LG04 vs LG12_1",
    "LG04 vs LG12_2",
    "LG12_1 vs LG12_2"
  )

  # Convert comparisons to an ordered factor and sort
  # the table by dataset and comparison
  table <- table %>%
    mutate(
      Comparison = factor(
        Comparison,
        levels = comparison_order
      )
    ) %>%
    arrange(
      factor(Dataset, levels = unique(Dataset)),
      Comparison
    )

  # -----------------------------
  # 6. Round summary statistics
  # -----------------------------
  # Round all LD summary statistics to four decimal places
  table <- table %>%
    mutate(
      Mean = round(Mean, 4),
      Median = round(Median, 4),
      IQR = round(IQR, 4)
    )

  # -----------------------------
  # 7. Write summary table as LaTeX
  # -----------------------------
  # Convert the summary data frame to a LaTeX table
  # using booktabs formatting, without row names
  writeLines(
    knitr::kable(
      table,
      format = "latex",
      booktabs = TRUE,
      row.names = FALSE,
      escape = TRUE
    ),
    con = file.path(
      figure_path,
      output_file
    )
  )

  # -----------------------------
  # 8. Return summary table invisibly
  # -----------------------------
  invisible(table)
}


# ============================================================
# FUNCTION: calculate_species_proportions()
# ============================================================
# Description:
#   Calculate the relative proportion of each species based
#   on its observed count.
#
#   Species proportions are calculated by dividing the count
#   of each species by the total count across all species.
#
# Arguments:
#   species_counts:
#     Data frame containing species identifiers and their
#     corresponding counts.
#
#   species_col:
#     Name of the column containing species identifiers
#     (default: "species").
#
#   count_col:
#     Name of the column containing species counts
#     (default: "count").
#
# Returns:
#   Data frame containing:
#     - species: Species identifiers.
#     - count: Original species counts.
#     - proportion: Relative proportion of each species
#                   calculated as count / total_count.
#
# Notes:
#   The input column names are standardised internally to
#   'species' and 'count'.
#
#   The function checks that:
#     - Required columns are present.
#     - Species identifiers and counts contain no NA values.
#     - Species counts are non-negative.
#     - Each species appears only once.
#     - The total species count is greater than zero.
#
#   Requires dplyr.
# ============================================================
calculate_species_proportions <- function(
  species_counts,
  species_col = "species",
  count_col = "count") {

  # -----------------------------
  # 1. Check required columns
  # -----------------------------
  # Verify that the input data frame contains the specified
  # species and count columns.
  required <- c(species_col, count_col)

  if (!all(required %in% names(species_counts))) {
    stop(
      "species_counts must contain columns: ",
      paste(required, collapse = ", ")
    )
  }

  # -----------------------------
  # 2. Standardise input columns
  # -----------------------------
  # Select the required columns and rename them to standard
  # names used throughout the function.
  # Convert species identifiers to character values.
  species_counts <- species_counts %>%
    dplyr::select(
      species = all_of(species_col),
      count = all_of(count_col)
    ) %>%
    dplyr::mutate(
      species = as.character(species)
    )

  # -----------------------------
  # 3. Validate input data
  # -----------------------------
  # Check for missing species identifiers or counts.
  if (anyNA(species_counts$species) ||
      anyNA(species_counts$count)) {
    stop("species_counts contains NA values.")
  }

  # Ensure that all species counts are non-negative.
  if (any(species_counts$count < 0)) {
    stop("Species counts must be non-negative.")
  }

  # Ensure that each species occurs only once in the input.
  if (anyDuplicated(species_counts$species)) {
    stop(
      "Each species must appear only once in species_counts."
    )
  }

  # -----------------------------
  # 4. Calculate total species count
  # -----------------------------
  # Sum the counts across all species to obtain the total
  # number of individuals or observations.
  total_count <- sum(species_counts$count)

  # Ensure that the total count is greater than zero.
  if (total_count == 0) {
    stop("Total species count is zero.")
  }

  # -----------------------------
  # 5. Calculate species proportions
  # -----------------------------
  # Calculate the relative proportion of each species
  # by dividing its count by the total species count.
  species_counts <- species_counts %>%
    dplyr::mutate(
      proportion = count / total_count
    )

  return(species_counts)
}


# ============================================================
# FUNCTION: prepare_spawning_table()
# ============================================================
# Description:
#   Prepare and standardise a spawning table containing
#   observed spawning counts between species pairs.
#
#   Species pairs are treated as unordered comparisons,
#   meaning that a pairing between species A and species B
#   is considered equivalent to a pairing between species B
#   and species A.
#
#   Counts belonging to equivalent species pairs are
#   aggregated into a single observation.
#
# Arguments:
#   spawning_table:
#     Data frame containing spawning observations between
#     pairs of species.
#
#   species1_col:
#     Name of the column containing the first species
#     identifier (default: "species1").
#
#   species2_col:
#     Name of the column containing the second species
#     identifier (default: "species2").
#
#   count_col:
#     Name of the column containing observed spawning counts
#     (default: "count").
#
# Returns:
#   Data frame containing:
#     - species1: First species identifier in standardised
#                 alphabetical order.
#     - species2: Second species identifier in standardised
#                 alphabetical order.
#     - observed: Total observed spawning count for each
#                 unordered species pair.
#
# Notes:
#   The input column names are standardised internally to
#   'species1', 'species2' and 'count'.
#
#   The function checks that:
#     - All required columns are present.
#     - Species identifiers and counts contain no NA values.
#     - Spawning counts are non-negative integers.
#
#   Species pairs are standardised using pmin() and pmax()
#   before aggregation to ensure that reciprocal pairings
#   are combined.
#
#   Requires dplyr.
# ============================================================
prepare_spawning_table <- function(
  spawning_table,
  species1_col = "species1",
  species2_col = "species2",
  count_col = "count") {

  # -----------------------------
  # 1. Check required columns
  # -----------------------------
  # Verify that the input data frame contains the specified
  # species identifier and spawning count columns.
  required <- c(
    species1_col,
    species2_col,
    count_col
  )

  if (!all(required %in% names(spawning_table))) {
    stop(
      "spawning_table must contain columns: ",
      paste(required, collapse = ", ")
    )
  }

  # -----------------------------
  # 2. Standardise input columns
  # -----------------------------
  # Select the required columns and rename them to standard
  # names used throughout the function.
  # Convert species identifiers to character values.
  spawning_table <- spawning_table %>%
    dplyr::select(
      species1 = all_of(species1_col),
      species2 = all_of(species2_col),
      count = all_of(count_col)
    ) %>%
    dplyr::mutate(
      species1 = as.character(species1),
      species2 = as.character(species2)
    )

  # -----------------------------
  # 3. Validate input data
  # -----------------------------
  # Check for missing species identifiers or spawning counts.
  if (anyNA(spawning_table[, c(
    "species1",
    "species2",
    "count"
  )])) {
    stop("spawning_table contains NA values.")
  }

  # Ensure that spawning counts are non-negative integers.
  if (any(spawning_table$count < 0) ||
      any(spawning_table$count != floor(spawning_table$count))) {
    stop("Spawning counts must be non-negative integers.")
  }

  # -----------------------------
  # 4. Standardise unordered species pairs
  # -----------------------------
  # Assign species identifiers to sp1 and sp2 in alphabetical
  # order using pmin() and pmax().
  # This ensures that reciprocal pairings (species A with B
  # and species B with A) are treated as the same comparison.
  # Aggregate observed spawning counts for each unique pair.
  spawning_table <- spawning_table %>%
    dplyr::mutate(
      sp1 = pmin(species1, species2),
      sp2 = pmax(species1, species2)
    ) %>%
    dplyr::group_by(sp1, sp2) %>%
    dplyr::summarise(
      observed = sum(count),
      .groups = "drop"
    ) %>%
    dplyr::rename(
      species1 = sp1,
      species2 = sp2
    )

  return(spawning_table)
}


# ============================================================
# FUNCTION: calculate_expected_spawning()
# ============================================================
# Description:
#   Calculate the expected proportion of spawning events
#   between two species under random pairing, based on their
#   relative abundances in the population.
#
#   Expected spawning proportions are calculated differently
#   depending on whether the two species are identical or
#   different.
#
# Arguments:
#   species1:
#     Identifier of the first species in the spawning pair.
#
#   species2:
#     Identifier of the second species in the spawning pair.
#
#   species_proportions:
#     Data frame containing species identifiers and their
#     relative proportions.
#     Expected columns include:
#       - species: Species identifiers.
#       - proportion: Relative proportion of each species.
#
#   proportion_col:
#     Name of the column containing species proportions
#     (default: "proportion").
#     Retained in the function definition but not currently
#     used in the calculation.
#
# Returns:
#   Numeric value representing the expected proportion
#   of spawning events for the specified species pair.
#
#   Returns NA_real_ if either species is missing from the
#   species proportions table or has a missing proportion.
#
# Notes:
#   For within-species pairings:
#
#     Expected proportion = p1^2
#
#   For between-species pairings:
#
#     Expected proportion = 2 * p1 * p2
#
#   where p1 and p2 represent the relative proportions of
#   the two species.
#
#   The factor of 2 accounts for both possible pairing
#   directions under random pairing.
# ============================================================
calculate_expected_spawning <- function(
  species1,
  species2,
  species_proportions,
  proportion_col = "proportion") {

  # -----------------------------
  # 1. Retrieve species proportions
  # -----------------------------
  # Extract the relative proportion of each species from
  # the species proportions table.
  p1 <- species_proportions$proportion[
    species_proportions$species == species1
  ]

  p2 <- species_proportions$proportion[
    species_proportions$species == species2
  ]

  # -----------------------------
  # 2. Check species availability
  # -----------------------------
  # Return NA if either species is missing from the table,
  # occurs more than once, or has a missing proportion.
  if (
    length(p1) != 1 ||
    length(p2) != 1 ||
    is.na(p1) ||
    is.na(p2)
  ) {
    return(NA_real_)
  }

  # -----------------------------
  # 3. Calculate expected spawning proportion
  # -----------------------------
  # For pairings between individuals of the same species,
  # calculate the expected proportion as the squared
  # relative abundance of that species.
  if (species1 == species2) {
    return(p1^2)
  } else {
    return(2 * p1 * p2)
  } 
}


# ============================================================
# FUNCTION: calculate_RI()
# ============================================================
# Description:
#   Calculate the reproductive isolation (RI) index for
#   a given species pairing by comparing observed and
#   expected spawning frequencies.
#
#   Different calculations are applied depending on whether
#   the pairing occurs within the same species or between
#   different species.
#
# Arguments:
#   spec1:
#     Identifier of the first species in the spawning pair.
#
#   spec2:
#     Identifier of the second species in the spawning pair.
#
#   observed:
#     Observed spawning count for the species pair.
#
#   expected:
#     Expected spawning count for the species pair under
#     random pairing.
#
# Returns:
#   Numeric value representing the reproductive isolation
#   index for the specified species pairing.
#
# Notes:
#   For within-species pairings:
#
#     RI = 1 - (expected / observed)
#
#   For between-species pairings:
#
#     RI = 1 - (observed / expected)
#
#   Positive RI values indicate fewer observed spawning
#   events than expected for between-species pairings,
#   or fewer observed events relative to expectation
#   under the within-species formulation.
#
#   The function does not explicitly handle zero observed
#   or expected counts, which may result in Inf or NaN values.
# ============================================================
calculate_RI <- function(
  spec1,
  spec2,
  observed,
  expected) {

  # -----------------------------
  # Calculate reproductive isolation
  # -----------------------------
  # Apply the appropriate RI formula depending on whether
  # the pairing involves the same species or different species.
  ifelse(
    spec1 == spec2,
    1 - (expected / observed),
    1 - (observed / expected)
  )
}


# ============================================================
# FUNCTION: calculate_global_RI()
# ============================================================
# Description:
#   Calculate reproductive isolation (RI) across all species
#   pairings using observed spawning frequencies and expected
#   spawning frequencies under random pairing.
#
#   The function first calculates relative species abundances,
#   standardises the spawning table and aggregates observed
#   spawning counts for each unordered species pair.
#
#   Expected spawning proportions are then calculated from
#   species abundances and converted into expected counts
#   using the total number of observed spawning events.
#
#   Finally, reproductive isolation is calculated for each
#   species pairing.
#
# Arguments:
#   spawning_table:
#     Data frame containing observed spawning counts between
#     species pairs.
#     Expected columns include species1, species2 and count.
#
#   species_counts:
#     Data frame containing the number of individuals or
#     observations for each species.
#     Expected columns include species and count.
#
#   species1_col:
#     Name of the column containing the first species
#     identifier in the spawning table
#     (default: "species1").
#
#   species2_col:
#     Name of the column containing the second species
#     identifier in the spawning table
#     (default: "species2").
#
#   spawning_count_col:
#     Name of the column containing observed spawning counts
#     (default: "count").
#
#   species_col:
#     Name of the column containing species identifiers
#     in the species counts table
#     (default: "species").
#
#   species_count_col:
#     Name of the column containing species counts
#     (default: "count").
#
# Returns:
#   A list containing three elements:
#
#   results:
#     Data frame containing the standardised species pairs,
#     observed spawning counts, expected spawning proportions,
#     expected spawning counts and calculated RI values.
#
#   species_proportions:
#     Data frame containing species counts and their
#     corresponding relative proportions.
#
#   N_pairing_total:
#     Total number of observed spawning events across
#     all species pairings.
#
# Notes:
#   Expected spawning proportions are calculated under
#   random pairing using species relative abundances.
#
#   For within-species pairings:
#
#     Expected proportion = p1^2
#
#   For between-species pairings:
#
#     Expected proportion = 2 * p1 * p2
#
#   Expected counts are calculated by multiplying the
#   expected proportions by the total number of observed
#   spawning events.
#
#   Species pairs are treated as unordered comparisons,
#   with reciprocal pairings aggregated before RI calculation.
#
#   The RI calculation uses different formulas for
#   within-species and between-species pairings.
#
#   The function prints the resulting spawning table
#   before returning the results.
#
#   Requires dplyr.
# ============================================================
calculate_global_RI <- function(
  spawning_table,
  species_counts,
  species1_col = "species1",
  species2_col = "species2",
  spawning_count_col = "count",
  species_col = "species",
  species_count_col = "count") {

  # -----------------------------
  # 1. Prepare species proportions
  # -----------------------------
  # Calculate the relative abundance of each species using
  # the provided species counts.
  # Standardise the input column names and validate the
  # species counts.
  species_proportions <- calculate_species_proportions(
    species_counts = species_counts,
    species_col = species_col,
    count_col = species_count_col
  )

  # -----------------------------
  # 2. Prepare spawning table
  # -----------------------------
  # Standardise the spawning table and aggregate observed
  # counts for each unordered species pair.
  # Reciprocal pairings are combined so that each species
  # pair is represented only once.
  spawning <- prepare_spawning_table(
    spawning_table = spawning_table,
    species1_col = species1_col,
    species2_col = species2_col,
    count_col = spawning_count_col
  )

  # -----------------------------
  # 3. Calculate total number of spawning events
  # -----------------------------
  # Sum observed spawning counts across all species pairs
  # to obtain the total number of spawning events.
  N_pairing_total <- sum(spawning$observed)

  if (N_pairing_total == 0) {
    stop("There are zero spawning observations.")
  }

  # -----------------------------
  # 4. Calculate expected spawning counts
  # -----------------------------
  # Calculate the expected spawning proportion for each
  # species pair based on their relative abundances.
  #
  # Convert expected proportions into expected spawning
  # counts by multiplying by the total number of observed
  # spawning events.
  spawning <- spawning %>%
    dplyr::mutate(
      expected_proportion = mapply(
        calculate_expected_spawning,
        species1,
        species2,
        MoreArgs = list(
          species_proportions = species_proportions
        )
      ),

      expected = expected_proportion * N_pairing_total
    )

  # -----------------------------
  # 5. Calculate reproductive isolation
  # -----------------------------
  # Calculate the RI index for each species pair using
  # its observed and expected spawning counts.
  #
  # Different formulas are applied to within-species
  # and between-species pairings.
  spawning <- spawning %>%
    dplyr::mutate(
      RI = calculate_RI(
        spec1 = species1,
        spec2 = species2,
        observed = observed,
        expected = expected
      )
    )

  # Display the final spawning table with observed and
  # expected counts and the corresponding RI values.   
  print(spawning)

  return(
    list(
      results = spawning,
      species_proportions = species_proportions,
      N_pairing_total = N_pairing_total
    )
  )
}


# ============================================================
# FUNCTION: analyse_single_pair()
# ============================================================
# Description:
#   Perform a pairwise linear discriminant analysis (LDA) between
#   two species using PCA scores as explanatory variables.
#
#   Classification performance is evaluated using stratified
#   cross-validation. The mean posterior probability assigned to
#   the correct species is subsequently transformed into a
#   phenotypic divergence estimate between 0 and 1.
#
# Arguments:
#   - pair   : Character vector containing the two species to
#              compare.
#   - dat    : Data frame containing PCA scores and a ".species"
#              column identifying species.
#   - pcs    : Character vector specifying the PCA score columns
#              used as explanatory variables in the LDA.
#   - nfolds : Maximum number of cross-validation folds.
#              Defaults to 10. The number of folds is adjusted
#              according to the sample size of the two species.
#   - seed   : Random seed used to generate cross-validation
#              folds. Defaults to 123.
#
# Returns:
#   A list containing:
#   - species_1              : First species in the comparison.
#   - species_2              : Second species in the comparison.
#   - n_1                    : Number of individuals of species 1
#                              retained for the analysis.
#   - n_2                    : Number of individuals of species 2
#                              retained for the analysis.
#   - n_classified           : Number of individuals classified
#                              during cross-validation.
#   - nfolds                 : Number of cross-validation folds used.
#   - accuracy               : Overall cross-validation
#                              classification accuracy.
#   - mean_p_correct         : Mean posterior probability assigned
#                              to the true species during
#                              cross-validation.
#   - phenotypic_divergence  : Divergence estimate calculated from
#                              mean_p_correct, ranging from 0 to 1.
#   - actual                 : Actual species labels for all
#                              individuals retained in pair_dat.
#   - predicted              : Species classifications from the
#                              final LDA fitted to all individuals.
#   - p_correct              : Cross-validation posterior
#                              probabilities assigned to the
#                              correct species.
#   - confusion              : Confusion matrix from the final LDA
#                              fitted to all individuals.
#   - lda_scores             : Linear discriminant scores from the
#                              final LDA.
#   - lda_loadings           : LDA scaling coefficients.
#
# Notes:
#   - Individuals with missing values in any selected PC are
#     excluded before analysis.
#   - At least three individuals per species are required.
#     Otherwise, the function returns NULL with a warning.
#   - Cross-validation folds are stratified so that individuals
#     from both species are represented in each fold.
#   - The number of folds cannot exceed the sample size of either
#     species.
#   - Classification accuracy and mean posterior probability are
#     calculated using cross-validation predictions.
#   - A separate final LDA is fitted using all retained individuals
#     to obtain discriminant scores, classifications and loadings.
#   - The confusion matrix and predicted classifications therefore
#     describe the final model fitted to the complete pairwise
#     dataset, rather than the cross-validation predictions.
#   - Requires: MASS, dplyr, tibble
# ============================================================
analyse_single_pair <- function(
    pair,
    dat,
    pcs,
    nfolds = 10,
    seed = 123) {

  # -----------------------------
  # 1. Initialise pairwise analysis
  # -----------------------------
  set.seed(seed)

  species_1 <- pair[1]
  species_2 <- pair[2]

  # -----------------------------
  # 2. Select the two species and remove incomplete observations
  # -----------------------------
  pair_dat <- dat %>%
    dplyr::filter(.species %in% c(species_1, species_2)) %>%
    dplyr::filter(dplyr::if_all(dplyr::all_of(pcs), ~ !is.na(.x)))

  n_1 <- sum(pair_dat$.species == species_1)
  n_2 <- sum(pair_dat$.species == species_2)

  # -----------------------------
  # 3. Check minimum sample size
  # -----------------------------
  if (n_1 < 3 || n_2 < 3) {
    warning(
      "Skipping ", species_1, " vs ", species_2,
      ": fewer than 3 individuals in one species."
    )
    return(NULL)
  }

  # -----------------------------
  # 4. Determine number of cross-validation folds
  # -----------------------------
  folds_used <- min(nfolds, n_1, n_2)

  # -----------------------------
  # 5. Generate stratified cross-validation folds
  # -----------------------------
  fold_id <- integer(nrow(pair_dat))

  for (sp in c(species_1, species_2)) {
    idx <- which(pair_dat$.species == sp)
    fold_id[idx] <- sample(
      rep(seq_len(folds_used), length.out = length(idx))
    )
  }

  # -----------------------------
  # 6. Perform cross-validation
  # -----------------------------
  predictions <- vector("list", folds_used)

  for (fold in seq_len(folds_used)) {
    
    # Separate training and testing individuals
    train <- pair_dat[fold_id != fold, , drop = FALSE]
    test  <- pair_dat[fold_id == fold, , drop = FALSE]

    # Define LDA formula using selected PCA scores
    formula_lda <- as.formula(
      paste(".species ~", paste(pcs, collapse = " + "))
    )

    # Fit LDA using the training data
    fit <- MASS::lda(
      formula_lda,
      data = train
    )

    # Predict species identity for held-out individuals
    pred <- predict(fit, newdata = test)

    # Extract posterior probability assigned to the true species
    p_correct <- pred$posterior[
      cbind(
        seq_len(nrow(pred$posterior)),
        match(test$.species, colnames(pred$posterior))
      )
    ]

    # Store observed labels, predicted labels and posterior probabilities
    predictions[[fold]] <- tibble::tibble(
      species = test$.species,
      predicted = pred$class,
      p_correct = p_correct
    )
  }

  predictions <- dplyr::bind_rows(predictions)

  # -----------------------------
  # 7. Calculate cross-validation performance
  # -----------------------------
  # Proportion of individuals correctly classified
  accuracy <- mean(
    predictions$species == predictions$predicted
  )

  # Mean posterior probability assigned to the true species
  mean_p_correct <- mean(
    predictions$p_correct,
    na.rm = TRUE
  )

  # -----------------------------
  # 8. Convert classification performance to phenotypic divergence
  # -----------------------------
  phenotypic_divergence <- max(
    0,
    min(
      1,
      2 * mean_p_correct - 1
    )
  )

  # -----------------------------
  # 9. Fit final LDA using all individuals
  # -----------------------------
  formula_lda <- as.formula(
    paste(".species ~", paste(pcs, collapse = " + "))
  )

  final_lda <- MASS::lda(
    formula_lda,
    data = pair_dat
  )

  # Obtain predictions and discriminant scores from the final model
  pred_final <- predict(final_lda)

  # -----------------------------
  # 10. Return pairwise results
  # -----------------------------
  list(
    species_1 = species_1,
    species_2 = species_2,
    n_1 = n_1,
    n_2 = n_2,
    n_classified = nrow(predictions),
    nfolds = folds_used,
    accuracy = accuracy,
    mean_p_correct = mean_p_correct,
    phenotypic_divergence = phenotypic_divergence,

    actual = pair_dat$.species,
    predicted = pred_final$class,
    p_correct = predictions$p_correct,

    confusion = table(
      Actual = pair_dat$.species,
      Predicted = pred_final$class
    ),

    lda_scores = as.data.frame(pred_final$x),
    lda_loadings = as.data.frame(final_lda$scaling)
  )
}


# ============================================================
# FUNCTION: pairwise_phenotypic_divergence()
# ============================================================
# Description:
#   Calculate pairwise phenotypic divergence between all species
#   using linear discriminant analysis (LDA) on PCA scores.
#
#   Each species pair is analysed independently using
#   stratified cross-validation. Classification performance is
#   used to estimate phenotypic divergence on a scale from 0 to 1.
#
# Arguments:
#   - pc_table : Data frame containing PCA scores and a species
#                identification column.
#   - pcs      : Character vector specifying the PCA score columns
#                to use in the analysis. Defaults to PC1–PC15.
#   - spec     : Name of the column identifying species.
#                Defaults to "spec".
#   - nfolds   : Maximum number of cross-validation folds.
#                Defaults to 10. The actual number of folds is
#                adjusted for each pair according to sample size.
#   - seed     : Random seed used to generate cross-validation
#                folds. Defaults to 123.
#
# Returns:
#   A list containing:
#   - summary  : Data frame with one row per successfully analysed
#                species pair, including sample size, number of
#                folds, classification accuracy, mean probability
#                assigned to the correct species, and estimated
#                phenotypic divergence.
#   - pairwise : List containing the detailed results for each
#                successfully analysed species pair.
#   - species  : Sorted character vector of species included in
#                the input dataset.
#   - pcs      : PCA score columns used in the analysis.
#
# Notes:
#   - All unique species combinations are analysed.
#   - Species with fewer than three individuals in a given pair
#     are excluded from that pairwise analysis.
#   - Cross-validation folds are stratified by species.
#   - Phenotypic divergence is calculated as:
#       max(0, min(1, 2 * mean_p_correct - 1))
#     where mean_p_correct is the mean posterior probability
#     assigned to the true species across cross-validation folds.
#   - A divergence value of 0 indicates low classification
#     performance, whereas values approaching 1 indicate strong
#     discrimination between the two species.
#   - Failed pairwise analyses returning NULL are removed.
#   - The function relies on analyse_single_pair() for the
#     pairwise LDA and cross-validation procedure.
#   - Requires: dplyr, tibble
# ============================================================
pairwise_phenotypic_divergence <- function(
    pc_table,
    pcs = paste0("PC", 1:15),
    spec = "spec",
    nfolds = 10,
    seed = 123) {

  # -----------------------------
  # 1. Prepare PCA data
  # -----------------------------
  dat <- pc_table %>%
    dplyr::select(dplyr::all_of(c(spec, pcs))) %>%
    dplyr::mutate(
      .species = as.character(.data[[spec]])
    ) %>%
    dplyr::filter(!is.na(.species))
  # print(dat)

  # -----------------------------
  # 2. Identify species and generate all pairwise combinations
  # -----------------------------
  species <- sort(unique(dat$.species))
  if (length(species) < 2) {
    stop("Less than two species found in the phenotype dataset.")
  }

  pairs <- combn(species, 2, simplify = FALSE)

  # -----------------------------
  # 3. Analyse every species pair
  # -----------------------------
  results <- lapply(
    pairs,
    analyse_single_pair,
    dat = dat,
    pcs = pcs,
    nfolds = nfolds,
    seed = seed
  )
  # print(results[[3]])
  
  # -----------------------------
  # 4. Remove failed pairwise analyses
  # -----------------------------
  results <- results[
    !vapply(results, is.null, logical(1))
  ]
  # print(results[[3]])

  if (length(results) == 0) {
    stop("No species pairs could be successfully analysed.")
  }

  # -----------------------------
  # 5. Compile pairwise summary table
  # -----------------------------
  summary <- dplyr::bind_rows(
    lapply(
      results,
      function(x) {

        tibble::tibble(
          species_1 = x$species_1,
          species_2 = x$species_2,

          n_classified = x$n_classified,
          nfolds = x$nfolds,

          accuracy = x$accuracy,
          mean_p_correct = x$mean_p_correct,

          phenotypic_divergence =
            x$phenotypic_divergence
        )
      }
    )
  )

  list(
    summary = summary,
    pairwise = results,
    species = species,
    pcs = pcs
  )
}


# ============================================================
# FUNCTION: calculate_pheno_distance_lda()
# ============================================================
# Description:
#   Calculate pairwise phenotypic distances between species using
#   linear discriminant analysis (LDA) applied to PCA scores.
#
#   The function reads PCA data from a file, adds species and
#   geographic metadata, and performs pairwise LDA classification
#   using cross-validation. The mean posterior probability assigned
#   to the correct species is extracted as the phenotypic distance
#   and formatted for integration into the Fig3 dataset structure.
#
# Arguments:
#   - pca_file    : Path to the CSV file containing PCA scores.
#   - dataset     : Dataset identifier used to determine the
#                   geographic location associated with the data.
#   - level       : Geographic or analytical level assigned to
#                   the resulting phenotypic distances.
#   - species_info: Data frame containing species metadata.
#                   Expected columns include:
#                   'spec' (species codes) and 'Species'
#                   (species names).
#   - geo_table   : Data frame containing geographic metadata.
#                   Expected columns include:
#                   'geo' (geographic codes) and 'Locations'
#                   (geographic location names).
#   - pcs         : Character vector specifying the PCA score
#                   columns used in the LDA analysis.
#                   Defaults to PC1–PC15.
#   - nfolds      : Maximum number of cross-validation folds
#                   used in pairwise LDA. Defaults to 10.
#   - seed        : Random seed used to generate cross-validation
#                   folds. Defaults to 123.
#
# Returns:
#   A data frame containing pairwise phenotypic distances with
#   the following columns:
#   - level           : Analytical or geographic level supplied
#                       through the level argument.
#   - Location        : Geographic location associated with the
#                       dataset, or "all" for the specified
#                       combined dataset.
#   - species1        : Scientific name of the first species.
#   - species2        : Scientific name of the second species.
#   - distance_pheno  : Mean posterior probability assigned to
#                       the correct species during cross-validation.
#
# Notes:
#   - The first column of the PCA CSV file is assumed to contain
#     sample identifiers and is removed before metadata is added.
#   - Species and geographic metadata are added using
#     write_metadata_gxp().
#   - Pairwise phenotypic divergence is calculated using
#     pairwise_phenotypic_divergence().
#   - The output distance_pheno corresponds to mean_p_correct,
#     rather than the phenotypic_divergence metric calculated
#     by pairwise_phenotypic_divergence().
#   - Species codes are converted to scientific names using
#     case-insensitive matching against species_info.
#   - For dataset "lab_571_left_noflash", Location is assigned
#     the value "all".
#   - For other datasets, the geographic code is extracted from
#     the dataset identifier and matched against geo_table.
#   - The function stops if the geographic code cannot be matched
#     to geo_table.
#   - Requires: dplyr
#   - Depends on: write_metadata_gxp(),
#                 pairwise_phenotypic_divergence()
# ============================================================
calculate_pheno_distance_lda <- function(
    pca_file,
    dataset,
    level,
    species_info,
    geo_table,
    pcs = paste0("PC", 1:15),
    nfolds = 10,
    seed = 123) {
  
  # -----------------------------
  # 1. Read PCA
  # -----------------------------
  pca <- read.csv(
    pca_file,
    sep = ",",
    check.names = FALSE
  )
  
  # Remove first column (sample ID)
  pca <- pca[, -1, drop = FALSE]
  
  # Add species / metadata
  pc_table <- write_metadata_gxp(pca)
  
  # -----------------------------
  # 2. Calculate pairwise LDA phenotypic divergence
  # -----------------------------  
  lda_result <- pairwise_phenotypic_divergence(
    pc_table = pc_table,
    pcs = pcs,
    spec = "spec",
    nfolds = nfolds,
    seed = seed
  )
  
  # -----------------------------
  # 3. Convert LDA results to Fig3 format
  # -----------------------------  
  pheno_distance <- lda_result$summary %>%
    transmute(
      species1 = species_1,
      species2 = species_2,
      distance_pheno = mean_p_correct
    )
  
  pheno_distance <- pheno_distance %>%
    mutate(
      species1 = species_info$Species[
        match(
          tolower(species1),
          tolower(species_info$spec)
        )
      ],
      species2 = species_info$Species[
        match(
          tolower(species2),
          tolower(species_info$spec)
        )
      ]
    )
  
  # -----------------------------  
  # 4. Add dataset / geographic information
  # -----------------------------
  pheno_distance <- pheno_distance %>%
    mutate(
      level = level,
      dataset = dataset
    )
  
  # Assign location based on dataset identifier
  if (dataset == "lab_571_left_noflash") {
    pheno_distance$Location <- "all"
  } else {
    # Extract geographic code from dataset name
    location_code <- sub(
        "^lab_([A-Za-z]{3}).*$",
        "\\1",
        dataset
    )

    location_code <- tolower(
      location_code
    )

    # Match geographic code to location name
    location_match <- geo_table$Locations[tolower(geo_table$geo) == location_code]

    if (
      length(location_match) == 0 ||
      is.na(location_match[1])
      ) {

      stop(
        "Could not match location code '",
        location_code,
        "' from dataset '",
        dataset,
        "' to geo_table."
      )
    }

    pheno_distance$Location <- location_match[1]
  }

  # -----------------------------  
  # 5. Return final phenotypic distance table
  # -----------------------------    
  pheno_distance %>%
    select(
      level,
      Location,
      species1,
      species2,
      distance_pheno
    )
}


# ============================================================
# FUNCTION: average_pca_by_species()
# ============================================================
# Description:
#   Calculate average PCA eigenvector values for each species
#   to generate species-level coordinates for downstream
#   analyses, such as correlation analyses.
#
#   Species represented by fewer than the specified minimum
#   number of individuals are excluded before calculating
#   the average PC values.
#
# Arguments:
#   df:
#     Data frame containing individual PCA coordinates
#     and species information.
#
#   species_col:
#     Name of the column identifying species (default: "spec").
#
#   pc_prefix:
#     Prefix used to identify PCA columns (default: "PC").
#
#   min_n:
#     Minimum number of individuals required for a species
#     to be retained (default: 5).
#
# Returns:
#   A data frame containing one row per species, with the
#   average value of each retained PCA component.
#
# Notes:
#   All columns starting with the specified PC prefix are
#   included in the averaging.
#
#   Species with fewer than min_n individuals are excluded.
#
#   Requires dplyr.
# ============================================================
average_pca_by_species <- function(
  df,
  species_col = "spec",
  pc_prefix = "PC",
  min_n = 5) {

  # -----------------------------
  # 1. Identify species meeting the minimum sample size
  # -----------------------------
  # Count individuals per species and retain species
  # represented by at least min_n individuals.
  keep_species <- df %>%
    group_by(.data[[species_col]]) %>%
    summarise(n = n(), .groups = "drop") %>%
    filter(n >= min_n)

  # -----------------------------
  # 2. Filter individuals and identify PCA columns
  # -----------------------------
  # Keep only individuals belonging to eligible species
  # and identify columns containing PCA coordinates.
  df_filt <- df %>%
    filter(.data[[species_col]] %in% keep_species[[species_col]])


  pc_cols <- grep(paste0("^", pc_prefix), colnames(df_filt), value = TRUE)

  # -----------------------------
  # 3. Calculate average PCA coordinates per species
  # -----------------------------
  # Calculate the mean value of each PC across individuals
  # belonging to the same species.
  df_avg <- df_filt %>%
    group_by(.data[[species_col]]) %>%
    summarise(across(all_of(pc_cols), mean, na.rm = TRUE), .groups = "drop")

    return(df_avg)
}


# ============================================================
# FUNCTION: calculate_pheno_distance()
# ============================================================
# Description:
#   Calculate pairwise phenotypic distances between species using
#   Euclidean distances based on their average PCA coordinates.
#
#   The function reads PCA scores from a CSV file, adds species
#   metadata, and calculates the mean PCA coordinates for each
#   species. Euclidean distances are then calculated between all
#   species and converted into a pairwise distance table.
#
#   The resulting table is annotated with dataset and geographic
#   information and formatted for integration into the Fig3 dataset.
#
# Arguments:
#   - pca_file    : Path to the CSV file containing PCA scores.
#   - dataset     : Dataset identifier used to determine the
#                   geographic location associated with the data.
#   - level       : Geographic or analytical level assigned to
#                   the resulting phenotypic distances.
#   - species_info: Data frame containing species metadata.
#                   Expected columns include:
#                   'spec' (species codes) and 'Species'
#                   (species names).
#   - geo_table   : Data frame containing geographic metadata.
#                   Expected columns include:
#                   'geo' (geographic codes) and 'Locations'
#                   (geographic location names).
#
# Returns:
#   A data frame containing pairwise phenotypic distances with
#   the following columns:
#   - Location        : Geographic location associated with the
#                       dataset, or "all" for the specified
#                       combined dataset.
#   - species1        : Scientific name of the first species.
#   - species2        : Scientific name of the second species.
#   - distance_pheno  : Euclidean distance between the average
#                       PCA coordinates of the two species.
#   - dataset         : Dataset identifier supplied through the
#                       dataset argument.
#   - level           : Analytical or geographic level supplied
#                       through the level argument.
#
# Notes:
#   - The PCA data are read from a CSV file and species metadata
#     are added using write_metadata_gxp().
#   - Average PCA coordinates are calculated separately for each
#     species using average_pca_by_species(), with a minimum
#     sample size of one individual.
#   - Species codes are converted to character values before
#     species metadata are joined.
#   - Species codes are matched to scientific names using
#     species_info.
#   - Euclidean distances are calculated between species based
#     on their average PCA coordinates.
#   - Only unique species pairs are retained in the output:
#     self-distances and duplicate pairwise comparisons are
#     removed using species1 < species2.
#   - For dataset "lab_571_left_noflash", Location is assigned
#     the value "all".
#   - For other datasets, the geographic code is extracted from
#     the dataset identifier and matched against geo_table.
#   - The function stops if the geographic code cannot be matched
#     to geo_table.
#   - Requires: dplyr, tibble
#   - Depends on: write_metadata_gxp(),
#                 average_pca_by_species()
# ============================================================
calculate_pheno_distance <- function(
  pca_file,
  dataset,
  level,
  species_info,
  geo_table) {

  message(
      "  Reading: ",
      basename(pca_file)
  )

  # -----------------------------
  # 1. Read PCA
  # -----------------------------
  pca <- read.csv(
      pca_file,
      sep=","
  )

  # -----------------------------
  # 2. Add species and geographic metadata
  # -----------------------------
  pc_table <- write_metadata_gxp(
      pca
  )


  # -----------------------------
  # 3. Calculate average PCA coordinates for each species
  # -----------------------------
  pca_species <- average_pca_by_species(
      pc_table,
      species_col = "spec",
      pc_prefix = "PC",
      min_n = 1
  )

  # Make sure species codes are characters
  pca_species$spec <- as.character(
      pca_species$spec
  )

  # Prepare species code-to-name lookup table
  species_lookup <- species_info %>%
      select(
          spec,
          Species
      ) %>%
      distinct()

  # Add scientific species names
  pca_species <- pca_species %>%
      left_join(
          species_lookup,
          by = "spec"
      )

  # -----------------------------
  # 4. Convert average PCA coordinates into a distance matrix
  # -----------------------------
  # Use scientific species names as row names
  pca_mat <- pca_species %>%
              column_to_rownames("Species")

  message(
      "  PCA mat: ",
      basename(pca_file)
  )

  # Calculate Euclidean distances between species
  d <- dist(
      pca_mat,
      method = "euclidean"
  )

  # -----------------------------
  # 5. Convert distance matrix into a pairwise table
  # -----------------------------
  dmat <- as.data.frame(as.table(as.matrix(d))) %>%
      setNames(c("species1", "species2", "distance_pheno")) %>%
      mutate(
          species1 = as.character(species1),
          species2 = as.character(species2)
      ) %>%
      filter(species1 < species2)

  # -----------------------------
  # 6. Determine geographic location from dataset identifier
  # -----------------------------
  if (dataset == "lab_571_left_noflash") {
    Location <- "all"
  } else {
    location_code <- sub(
        "^lab_([A-Za-z]{3}).*$",
        "\\1",
        dataset
    )

    location_code <- tolower(
        location_code
    )

    location_match <- geo_table$Locations[
        tolower(
            geo_table$geo
        ) == location_code
    ]


    if (
        length(location_match) == 0 ||
        is.na(location_match[1])
    ) {

        stop(
            "Could not match location code '",
            location_code,
            "' from dataset '",
            dataset,
            "' to geo_table."
        )
    }

    Location <- location_match[1]
  }

  # -----------------------------
  # 7. Add dataset and geographic information
  # -----------------------------
  result <- dmat %>%
      mutate(
          dataset = dataset,
          level = level,
          Location = Location
      )
  print(result)

  # -----------------------------
  # 8. Standardise output column order
  # -----------------------------
  result <- result %>%
      select(
          Location,
          species1,
          species2,
          distance_pheno,
          dataset,
          level
      )

  result
}


# ============================================================
# FUNCTION: read_latex_table()
# ============================================================
# Description:
#   Read a simple LaTeX tabular table and convert it into an
#   R data frame.
#
#   The function removes LaTeX table formatting commands,
#   splits rows into columns, and uses the first data row
#   as the column names.
#
# Arguments:
#   - file: Path to the LaTeX table file.
#
# Returns:
#   A data frame containing the table values, with cleaned
#   column names and cell contents.
#
# Notes:
#   - LaTeX table commands such as \begin, \end, \toprule,
#     \midrule, and \bottomrule are removed.
#   - Rows are split using the "&" column separator.
#   - The function stops if rows contain different numbers
#     of columns.
#   - The first remaining row is treated as the header.
#   - Requires: base R
# ============================================================
read_latex_table <- function(file) {

  lines <- readLines(
    file,
    warn = FALSE
  )

  # -----------------------------
  # 1. Read table and clean whitespace
  # -----------------------------
  lines <- trimws(lines)

  # -----------------------------
  # Keep only rows containing table data
  # -----------------------------
  lines <- lines[
    lines != "" &
      !grepl("^\\\\begin\\{", lines) &
      !grepl("^\\\\end\\{", lines) &
      !grepl("^\\\\toprule", lines) &
      !grepl("^\\\\midrule", lines) &
      !grepl("^\\\\bottomrule", lines) &
      !grepl("^\\\\addlinespace", lines)
  ]

  # -----------------------------
  # 3. Remove LaTeX row endings: \\
  # -----------------------------
  lines <- gsub(
    "\\\\\\\\$",
    "",
    lines
  )

  lines <- trimws(lines)

  # -----------------------------
  # 4. Split rows into columns
  # -----------------------------
  rows <- strsplit(
    lines,
    "\\s*&\\s*"
  )

  # -----------------------------
  # 5. Check that all rows have the same number of columns
  # -----------------------------
  n_columns <- lengths(rows)

  if (length(unique(n_columns)) != 1) {
    stop(
      "LaTeX table contains rows with different numbers of columns: ",
      file
    )
  }

  # -----------------------------
  # 6. Convert to data frame
  # -----------------------------
  out <- as.data.frame(
    do.call(rbind, rows),
    stringsAsFactors = FALSE
  )

  # -----------------------------
  # 7. Use the first row as column names
  # -----------------------------
  names(out) <- trimws(
    as.character(out[1, ])
  )

  out <- out[
    -1,
    ,
    drop = FALSE
  ]

  # -----------------------------
  # 8. Clean column names nd cell values
  # -----------------------------
  names(out) <- gsub(
    "\\\\_",
    "_",
    names(out)
  )

  names(out) <- trimws(
    names(out)
  )

  out[] <- lapply(
    out,
    function(x) {
      trimws(as.character(x))
    }
  )

  rownames(out) <- NULL

  return(out)
}


# ============================================================
# FUNCTION: read_fst_tables()
# ============================================================
# Description:
#   Read pairwise genetic Fst values from LaTeX Tables S4 and
#   S5 and combine them into a standardised data frame.
#
#   Table S4 contains pairwise comparisons within locations,
#   while Table S5 contains comparisons across all locations.
#   Species and geographic codes are converted to their full
#   names using the supplied metadata tables.
#
# Arguments:
#   - s4_file            : Path to the LaTeX file containing
#                          Table S4 (within-location Fst).
#   - s5_file            : Path to the LaTeX file containing
#                          Table S5 (across-location Fst).
#   - species_info       : Data frame containing species codes
#                          and species names.
#   - geo_table          : Data frame containing geographic
#                          codes and location names.
#   - species_code_col   : Name of the species-code column in
#                          species_info. Default: "spec".
#   - species_name_col   : Name of the species-name column in
#                          species_info. Default: "Species".
#   - geo_code_col       : Name of the geographic-code column
#                          in geo_table. Default: "geo".
#   - location_name_col  : Name of the location-name column
#                          in geo_table. Default: "Locations".
#
# Returns:
#   A data frame containing pairwise genetic distances with
#   the following columns:
#   - level          : Comparison level ("location" or "all").
#   - Location       : Full geographic location name, or "all".
#   - species1       : Scientific name of the first species.
#   - species2       : Scientific name of the second species.
#   - distance_geno  : Pairwise Fst value.
#
# Notes:
#   - Both tables are read using read_latex_table().
#   - Species and geographic codes are matched without
#     distinguishing between uppercase and lowercase letters.
#   - The function stops if required columns are missing,
#     lookup codes are duplicated, or codes cannot be matched.
#   - Fst values are converted to numeric; conversion failures
#     generate warnings.
#   - Species pairs are sorted alphabetically to ensure that
#     comparisons are represented consistently.
#   - Duplicate comparisons within the same level and location
#     generate a warning but are not removed.
#   - Requires: dplyr
#   - Depends on: read_latex_table()
# ============================================================
read_fst_tables <- function(
  s4_file,
  s5_file,
  species_info,
  geo_table,
  species_code_col = "spec",
  species_name_col = "Species",
  geo_code_col = "geo",
  location_name_col = "Locations") {

  # -----------------------------
  # 1. Check required metadata columns
  # -----------------------------
  required_species_cols <- c(
    species_code_col,
    species_name_col
  )

  missing_species_cols <- setdiff(
    required_species_cols,
    names(species_info)
  )

  if (length(missing_species_cols) > 0) {

    stop(
      "Missing column(s) in species_info: ",
      paste(missing_species_cols, collapse = ", ")
    )
  }

  required_geo_cols <- c(
    geo_code_col,
    location_name_col
  )

  missing_geo_cols <- setdiff(
    required_geo_cols,
    names(geo_table)
  )

  if (length(missing_geo_cols) > 0) {

    stop(
      "Missing column(s) in geo_table: ",
      paste(missing_geo_cols, collapse = ", ")
    )
  }

  # -----------------------------
  # 2. Create species lookup table
  # -----------------------------
  species_lookup <- data.frame(
    code = tolower(
      trimws(
        as.character(
          species_info[[species_code_col]]
        )
      )
    ),

    species_name = as.character(
      species_info[[species_name_col]]
    ),

    stringsAsFactors = FALSE
  )

  # Check for duplicate species codes
  if (anyDuplicated(species_lookup$code)) {
    duplicated_codes <- unique(
      species_lookup$code[
        duplicated(species_lookup$code)
      ]
    )

    stop(
      "Duplicate species codes in species_info: ",
      paste(duplicated_codes, collapse = ", ")
    )
  }

  # -----------------------------
  # 3. Helper: convert species codes into full names
  # -----------------------------
  convert_species <- function(x) {
    x_clean <- tolower(
      trimws(
        as.character(x)
      )
    )

    result <- species_lookup$species_name[
      match(
        x_clean,
        species_lookup$code
      )
    ]

    # Stop if species codes are missing
    if (any(is.na(result))) {

      missing_codes <- unique(
        x_clean[is.na(result)]
      )

      stop(
        "Could not match species code(s): ",
        paste(missing_codes, collapse = ", ")
      )
    }

    return(result)
  }

  # -----------------------------
  # 4. Create geographic lookup table
  # -----------------------------
  geo_lookup <- data.frame(
    geo_code = tolower(
      trimws(
        as.character(
          geo_table[[geo_code_col]]
        )
      )
    ),
    Location = as.character(
      geo_table[[location_name_col]]
    ),
    stringsAsFactors = FALSE
  )

  # Check for duplicate geographic codes
  if (anyDuplicated(geo_lookup$geo_code)) {
    duplicated_codes <- unique(
      geo_lookup$geo_code[
        duplicated(geo_lookup$geo_code)
      ]
    )

    stop(
      "Duplicate geographic codes in geo_table: ",
      paste(duplicated_codes, collapse = ", ")
    )
  }

  # -----------------------------
  # 5. Read and process Table S4: within-location comparisons
  # -----------------------------
  s4 <- read_latex_table(
    s4_file
  )

  # Check expected columns
  required_s4_cols <- c(
    "Location",
    "Species1",
    "Species2",
    "Fst"
  )

  missing_s4_cols <- setdiff(
    required_s4_cols,
    names(s4)
  )

  if (length(missing_s4_cols) > 0) {
    stop(
      "Missing column(s) in Table S4: ",
      paste(missing_s4_cols, collapse = ", ")
    )
  }

  # Convert Fst values to numeric
  s4$Fst <- as.numeric(
    s4$Fst
  )

  if (any(is.na(s4$Fst))) {
    warning(
      "Some Fst values in Table S4 could not be converted to numeric."
    )
  }

  # Convert geographic codes into full location names
  location_code <- tolower(
    trimws(
      s4$Location
    )
  )

  location_full <- geo_lookup$Location[
    match(
      location_code,
      geo_lookup$geo_code
    )
  ]

  if (any(is.na(location_full))) {
    missing_locations <- unique(
      location_code[
        is.na(location_full)
      ]
    )

    stop(
      "Could not match location code(s) from Table S4: ",
      paste(missing_locations, collapse = ", ")
    )
  }

  # Standardise Table S4 output
  s4_out <- data.frame(
    level = "location",
    Location = location_full,
    species1 = convert_species(
      s4$Species1
    ),
    species2 = convert_species(
      s4$Species2
    ),
    distance_geno = s4$Fst,
    stringsAsFactors = FALSE
  )

  # -----------------------------
  # 6. Read and process Table S5: across-location comparisons
  # -----------------------------
  s5 <- read_latex_table(
    s5_file
  )

  # Check expected columns
  required_s5_cols <- c(
    "Species_pair",
    "Fst"
  )

  missing_s5_cols <- setdiff(
    required_s5_cols,
    names(s5)
  )

  if (length(missing_s5_cols) > 0) {
    stop(
      "Missing column(s) in Table S5: ",
      paste(missing_s5_cols, collapse = ", ")
    )
  }

  # Split species pairs
  species_pair <- trimws(
    s5$Species_pair
  )

  pair_split <- strsplit(
    species_pair,
    "\\s*-\\s*"
  )

  # Check that every pair has exactly two species
  if (any(lengths(pair_split) != 2)) {
    bad_pairs <- species_pair[
      lengths(pair_split) != 2
    ]

    stop(
      "Could not parse species pair(s) in Table S5: ",
      paste(bad_pairs, collapse = ", ")
    )
  }

  species1_code <- vapply(
    pair_split,
    function(x) trimws(x[1]),
    character(1)
  )

  species2_code <- vapply(
    pair_split,
    function(x) trimws(x[2]),
    character(1)
  )

  # Convert Fst values to numeric
  s5$Fst <- as.numeric(
    s5$Fst
  )

  if (any(is.na(s5$Fst))) {
    warning(
      "Some Fst values in Table S5 could not be converted to numeric."
    )
  }

  # Standardise Table S5 output
  s5_out <- data.frame(
    level = "all",
    Location = "all",
    species1 = convert_species(
      species1_code
    ),
    species2 = convert_species(
      species2_code
    ),
    distance_geno = s5$Fst,
    stringsAsFactors = FALSE
  )

  # -----------------------------
  # 7. Combine Tables S4 and S5
  # -----------------------------
  geno_distances_fst <- dplyr::bind_rows(
    s4_out,
    s5_out
  )

  # -----------------------------
  # 8. Normalize species pair order
  # -----------------------------
  # Ensure that A-B and B-A comparisons have the same ordering
  species_pair_sorted <- t(
    apply(
      geno_distances_fst[
        c("species1", "species2")
      ],
      1,
      sort
    )
  )

  geno_distances_fst$species1 <- species_pair_sorted[, 1]

  geno_distances_fst$species2 <- species_pair_sorted[, 2]

  # -----------------------------
  # 9. Check for duplicate species comparisons
  # -----------------------------
  duplicate_pairs <- geno_distances_fst %>%
    dplyr::count(
      level,
      Location,
      species1,
      species2
    ) %>%
    dplyr::filter(
      n > 1
    )

  if (nrow(duplicate_pairs) > 0) {
    warning(
      "Duplicate species comparisons detected in Fst tables."
    )
  }

  # -----------------------------
  # 10. Standardise output columns
  # -----------------------------
  geno_distances_fst <- geno_distances_fst %>%
    dplyr::select(
      level,
      Location,
      species1,
      species2,
      distance_geno
    )

  return(geno_distances_fst)
}


# ============================================================
# FUNCTION: plot_speciation_paper()
# ============================================================
# Description:
#   Create a publication-style plot showing the relationship
#   between two measures of divergence or reproductive
#   isolation, with species logos used to identify comparisons.
#
#   The function creates separate plots for comparisons across
#   all locations and comparisons within locations. It fits a
#   linear mixed-effects model and displays the estimated
#   relationship between the selected variables.
#
# Arguments:
#   - data                 : Data frame containing pairwise
#                            species comparisons, divergence
#                            values, and metadata.
#   - species_meta         : Data frame containing species names
#                            and logo image links. Expected
#                            columns include 'Species' and 'link'.
#   - x                    : Name of the variable used on the
#                            x-axis and as the model predictor.
#   - y                    : Name of the variable used on the
#                            y-axis and as the model response.
#   - colour               : Optional column name used to colour
#                            points according to a continuous
#                            variable. Default: NULL.
#   - x_label              : Optional x-axis label. Default: NULL.
#   - y_label              : Optional y-axis label. Default: NULL.
#   - colour_label         : Optional legend title for the
#                            colour scale. Default: NULL.
#   - label_species_pair   : Logical. If TRUE, species logos and
#                            connecting labels are displayed.
#                            Default: TRUE.
#   - label_location       : Logical. If TRUE, location names
#                            are displayed on the within-location
#                            plot. Default: TRUE.
#   - legend_bottom_right  : Logical. If TRUE, the model label
#                            and legend are positioned towards
#                            the bottom-right. Default: FALSE.
#   - panel                : Selects which plot to return:
#                            "all" for comparisons across all
#                            locations, or "location" for
#                            within-location comparisons.
#
# Returns:
#   A ggplot object showing either:
#   - Between-species comparisons across all locations; or
#   - Comparisons between sympatric species within locations.
#
# Notes:
#   - A linear mixed-effects model is fitted using x as the
#     predictor, y as the response, and species1 and species2
#     as random intercepts.
#   - Model residuals are inspected using a Q-Q plot and
#     histogram.
#   - The estimated coefficient and p-value for x are added
#     to the plot.
#   - Species logos are positioned around their corresponding
#     data points to help identify species pairs.
#   - Separate label-positioning functions are used for
#     between-location and within-location comparisons.
#   - If colour is supplied, a continuous colour gradient is
#     used for the points.
#   - Requires: dplyr, ggplot2, ggimage, patchwork, grid,
#               lme4, scales
# ============================================================
plot_speciation_paper <- function(
  data,
  species_meta,
  x,
  y,
  colour = NULL,
  x_label = NULL,
  y_label = NULL,
  colour_label = NULL,
  label_species_pair = TRUE,
  label_location = TRUE,
  legend_bottom_right = FALSE,
  panel = c("all", "location")) {

  library(dplyr)
  library(ggplot2)
  library(ggimage)
  library(patchwork)
  library(grid)

  # -----------------------------
  # 1. Select the panel to display
  # -----------------------------
  panel <- match.arg(panel)

  # -----------------------------
  # 2. Prepare data and separate comparison levels
  # -----------------------------
  data <- data %>%
    mutate(
      species_pair = paste(
        species1,
        species2,
        sep = " – "
      )
    )

  data_all <- data %>%
    filter(level == "all") #%>%
    # arrange(distance_geno)
  
  data_location <- data %>%
    filter(level == "location") #%>%
    # arrange(distance_geno)

  # -----------------------------
  # 3. Prepare species logos, colours, and statistical model
  # -----------------------------
  # Create lookup table linking species names to logo images
  logo_map <- setNames(
    species_meta$link,
    species_meta$Species
  )

  # Select colours according to the requested panel
  colours <- if (panel == "all") {
    c(
      low = "#F2E4D0",
      mid = "#D09F64",
      high = "#8C5F2D"
    )
  } else {
    c( low = "#F0D4E0",
    mid = "#D06495",
    high = "#8F315D")
  }

  # Fit a mixed-effects model with species identity as random effects
  formula <- as.formula(
    paste0(
      y,
      " ~ ",
      x,
      " + (1 | species1) + (1 | species2)"
    )
  )
  
  model <- lmer(
    formula,
    data = data %>% filter(level == panel)
  )
  
  print(summary(model))

  # -----------------------------
  # 4. Inspect model residuals
  # -----------------------------  
  res <- resid(model)

  # Set up a 1x2 side-by-side plot window
  par(mfrow = c(1, 2))

  # Q-Q Plot (Primary check)
  qqnorm(res, main = paste("Q-Q Plot:", panel))
  qqline(res, col = "red", lwd = 2)

  # Histogram with normal curve overlay
  hist(res, probability = TRUE, breaks = 20, col = "lightgray",
      main = paste("Residuals:", panel), xlab = "Residuals")
  curve(dnorm(x, mean = mean(res), sd = sd(res)), add = TRUE, col = "blue", lwd = 2)

  # Reset plot layout
  par(mfrow = c(1, 1))

  # -----------------------------
  # 5. Extract model coefficient and p-value
  # ----------------------------- 
  model_summary <- summary(model)

  beta <- model_summary$coefficients[
    x,
    "Estimate"
  ]
  
  p_value <- model_summary$coefficients[
    x, "Pr(>|t|)"
  ]
  
  model_label <- sprintf(
    # "%s\n~\n%s\n\n"
    "\u03b2 = %.2f\np = %.3g",
    # y_label,
    # x_label,
    beta,
    p_value
  )

  # -----------------------------
  # 6. Define label-positioning function for location comparisons
  # ----------------------------- 
  box_width  <- 0.065
  box_height <- 0.003

  # Helper: layout of point labels
  make_labels <- function(
    df,
    panel = c("all", "location")) {

    panel <- match.arg(panel)

    # Return an empty data frame if there are no comparisons
    if (nrow(df) == 0) {
      return(df)
    }

    # -----------------------------
    # i. Prepare species-pair labels
    # -----------------------------
    df <- df %>%
      arrange(.data[[y]]) %>%
      mutate(
        point_id = row_number(),

        name1 = paste0(
          "H. ",
          species1
        ),

        name2 = paste0(
          "H. ",
          species2
        ),

        ri_one = .data[[x]] >= 0.999
      )


    # -----------------------------
    # ii. Position labels for comparisons with RI < 1
    # -----------------------------
    df_non1 <- df %>%
      filter(!ri_one) %>%
      arrange(.data[[y]]) %>%
      mutate(
        label_id = row_number()
      )

    if (nrow(df_non1) > 0) {

      if (panel == "all") {

        x_offset <- 0
        y_offset <- 0

      } else {

        x_offset <- 0
        y_offset <- 0.004
      }

      df_non1 <- df_non1 %>%
        mutate(
          x_direction = ifelse(
            label_id %% 2 == 1,
            1,
            -1
          ),

          box_x =
            .data[[x]] +
            x_direction * x_offset,

          box_y =
            .data[[y]] +
            ifelse(
              label_id %% 2 == 1,
              y_offset,
              -y_offset
            )

        )
    }

    # -----------------------------
    # iii. Position labels for comparisons with RI = 1
    # -----------------------------
    df_one <- df %>%
      filter(ri_one) %>%
      arrange(.data[[y]]) %>%
      mutate(
        label_id = row_number()
      )

    if (nrow(df_one) > 0) {

      right_x <- if(panel == "all") {
        1.01
      } else {
        1.043
      }

      # Minimum vertical spacing between labels
      min_spacing <- if (panel == "all") {
        0
      } else {
        0.008
      }

      y_values <- df_one[[y]]

      # Keep labels aligned with points when possible,
      # but spread them if they are too close together
      box_y <- y_values

      if (length(y_values) > 1) {

        for (i in 2:length(box_y)) {
          if (box_y[i] < box_y[i - 1] + min_spacing) {
            box_y[i] <- box_y[i - 1] + min_spacing
          }
        }

        # Centre the labels around their original positions
        shift <- mean(box_y - y_values)
        box_y <- box_y - shift
      }

      df_one <- df_one %>%
        mutate(
          box_x = right_x,
          box_y = box_y
        )
    }

    # -----------------------------
    # iv. Combine label position
    # -----------------------------
    labels <- bind_rows(
      df_non1,
      df_one
    )

    if (nrow(labels) == 0) {
      return(labels)
    }

    # -----------------------------
    # v. Calculate label-box geometry and logo positions
    # -----------------------------
    labels <- labels %>%
      mutate(
        box_xmin =
          box_x - box_width / 2,
        box_xmax =
          box_x + box_width / 2,
        box_ymin =
          box_y - box_height / 2,
        box_ymax =
          box_y + box_height / 2,
        segment_xend = ifelse(
          ri_one,
          box_xmin,
          .data[[x]]
        ),
        species1_x =
          box_x - box_width * 0.2,
        species2_x =
          box_x + box_width * 0.2,
        logo_y = 
          box_y + box_height * 0.1,
        name_y =
          box_y - box_height * 0.18,
        link1 =
          unname(logo_map[species1]),
        link2 =
          unname(logo_map[species2])
      )

    return(labels)
  }

  # Calculate label positions for within-location comparisons
  labels_location <- make_labels(
    data_location,
    panel = "location"
  )

  # -----------------------------
  # 7. Define label-positioning function for all-location data
  # -----------------------------
  # Helper: layout of point labels
  make_labels_all <- function(df) {
    if (nrow(df) == 0) {
      return(df)
    }

    # -----------------------------
    # i. Prepare species-pair labels
    # -----------------------------
    df <- df %>%
      arrange(.data[[y]]) %>%
      mutate(
        point_id = row_number(),
        name1 = paste0("H. ", species1),
        name2 = paste0("H. ", species2),
        ri_one = .data[[x]] >= 0.99998
      )

    # -----------------------------
    # ii. Position labels above or below their corresponding points
    # -----------------------------
    labels <- df %>%
      mutate(
        label_id = row_number(),
        box_x = .data[[x]],
        box_y = ifelse(
          ri_one,
          .data[[y]] - 0.003,
          .data[[y]] + 0.003
        )
      )

    # -----------------------------
    # iii. Move labels vertically when they overlap other points
    # -----------------------------
    if (nrow(labels) > 1) {
      for (i in seq_len(nrow(labels))) {
        attempts <- 0

        repeat {
          xmin <- labels$box_x[i] - box_width / 2
          xmax <- labels$box_x[i] + box_width / 2
          ymin <- labels$box_y[i] - box_height / 2
          ymax <- labels$box_y[i] + box_height / 2
          # Check whether the label box overlaps any data points
          overlaps <- (
            df[[x]] >= xmin &
            df[[x]] <= xmax &
            df[[y]] >= ymin &
            df[[y]] <= ymax
          )

          # Ignore the point associated with the current label
          overlaps[i] <- FALSE

          if (!any(overlaps) || attempts >= 50) {
            break
          }

          # Move the label slightly upwards
          labels$box_y[i] <- labels$box_y[i] + 0.002
          attempts <- attempts + 1
        }
      }
    }

    # -----------------------------
    # iv. Calculate label-box geometry and logo positions
    # -----------------------------
    labels <- labels %>%
      mutate(
        box_xmin = box_x - box_width / 2,
        box_xmax = box_x + box_width / 2,
        box_ymin = box_y - box_height / 2,
        box_ymax = box_y + box_height / 2,
        segment_xend = .data[[x]],
        # Keep the two logos horizontally aligned
        species1_x = box_x - box_width * 0.01,
        species2_x = box_x + box_width * 0.01,
        # Logo pair position
        logo_y = box_y + box_height * 0.02,
        name_y = box_y - box_height * 0.18,
        link1 = unname(logo_map[species1]),
        link2 = unname(logo_map[species2])
      )

    return(labels)
  }

  # Calculate label positions for comparisons across all locations
  labels_all <- make_labels_all(
    data_all
  )

  # -----------------------------
  # 8. Define common plot theme
  # -----------------------------
  paper_theme <- theme_classic(
    base_size = 15
  ) +
  theme(
    axis.title = element_text(size = 27),
    axis.text = element_text(size = 22),
    plot.title = element_text(
      size = 30,
      face = "bold"
    ),
    plot.margin = margin(
      8, 55, 8, 8
    ),
    legend.position = if (legend_bottom_right) {
      c(0.96, 0.04)
    } else {
      c(0.04, 0.96)
    },
    legend.justification = if (legend_bottom_right) {
      c(1, 0)
    } else {
      c(0, 1)
    },
    legend.background = element_rect(
      fill = "white",
      colour = "black",
      linewidth = 0.3
    ),
    legend.key.height = unit(
      0.8, "cm"
    ),
    legend.key.width = unit(
      1.5, "cm"
    ),
    legend.margin = margin(
      4, 4, 4, 4
    ),
    legend.title = element_text(size = 27),
    legend.text = element_text(size = 22)
  )

  # -----------------------------
  # 9. PANEL A: BETWEEN-SPECIES COMPARISONS
  # -----------------------------
  # Initialise plot and add the fitted model relationship
  p_all <- ggplot(
      data_all,
      aes(
        x = .data[[x]],
        y = .data[[y]]
      )
    ) +
    geom_abline(
      intercept = fixef(model)["(Intercept)"],
      slope = fixef(model)[x],
      colour = "black",
      linetype = "dashed",
      alpha = 0.7
    )

  # -----------------------------
  # i. Add species-pair pointers, boxes, and logos
  # -----------------------------
  if (label_species_pair) {
    p_all <- p_all +
      geom_segment(
        data = labels_all,
        aes(
          x = .data[[x]],
          y = .data[[y]],
          xend = box_x,
          yend = ifelse(
            box_y >= .data[[y]],
            box_ymin - 0.0025,
            box_ymax + 0.0025
          )
        ),
        inherit.aes = FALSE,
        linewidth = 0.3,
        alpha = 0.6,
        colour = colours["mid"]
      ) +

      geom_rect(
        data = labels_all,
        aes(
          xmin = box_xmin - 0.005,
          xmax = box_xmax + 0.005,
          ymin = box_ymin - 0.0025,
          ymax = box_ymax + 0.0025
        ),
        inherit.aes = FALSE,
        fill = "white",
        colour = "grey45",
        linewidth = 0
      ) +
      ggimage::geom_image(
        data = labels_all,
        aes(
          x = species1_x,
          y = logo_y,
          image = link1
        ),
        inherit.aes = FALSE,
        size = 0.07
      ) +

      ggimage::geom_image(
        data = labels_all,
        aes(
          x = species2_x,
          y = logo_y,
          image = link2
        ),
        inherit.aes = FALSE,
        size = 0.07
      ) #+

      # Optional: species names
      # geom_text(
      #   data = labels_all,
      #   aes(
      #     x = species1_x,
      #     y = name_y - 0.0015,
      #     label = name1
      #   ),
      #   inherit.aes = FALSE,
      #   size = 2,
      #   fontface = "italic"
      # ) +

      # geom_text(
      #   data = labels_all,
      #   aes(
      #     x = species2_x,
      #     y = name_y - 0.0015,
      #     label = name2
      #   ),
      #   inherit.aes = FALSE,
      #   size = 2,
      #   fontface = "italic"

      # )
    }

  # -----------------------------
  # ii. Add model statistics and plot formatting
  # -----------------------------
  p_all <- p_all +
    annotate(
      "text",
      x = if (legend_bottom_right) {
        max(data_all[[x]], na.rm = TRUE)
      } else {
        min(range(data_all[[x]], na.rm = TRUE))
      },
      y = if (legend_bottom_right) {
        min(data_all[[y]], na.rm = TRUE)
      } else {
        mean(range(data_all[[y]], na.rm = TRUE)) - 0.06
      },
      label = model_label,
      hjust = if (legend_bottom_right) 1 else 0.5,
      vjust = if (legend_bottom_right) 0 else -2,
      size = 7
    ) +
    labs(
      x = x_label,
      y = y_label,
      title = "Greater Caribbean"
    ) +
    coord_cartesian(
      xlim = range(data_all[[x]], na.rm = TRUE) + c(-1, 1) * diff(range(data_all[[x]], na.rm = TRUE)) * 0.04,
      ylim = range(data_all[[y]], na.rm = TRUE) + c(-1, 1) * diff(range(data_all[[y]], na.rm = TRUE)) * 0.03,
      clip = "off"
    ) +
    paper_theme

  # -----------------------------
  # iii. Add points and optional continuous colour scale
  # -----------------------------
  if (!is.null(colour)) {
    p_all <- p_all + 
      geom_point(
        aes(
          colour = .data[[colour]]
        ),
        alpha = 0.6,
        size = ifelse(panel == "all", 8, 8)
      ) + 
      scale_colour_gradientn(
        colours = unname(colours), 
        name = colour_label,
        breaks = c(
          min(p_all$data[[colour]], na.rm = TRUE),
          (min(p_all$data[[colour]], na.rm = TRUE) + max(p_all$data[[colour]], na.rm = TRUE)) / 2,
          max(p_all$data[[colour]], na.rm = TRUE)
        ),
        labels = scales::label_number(accuracy = 0.01),
        guide = guide_colourbar(
          direction = "horizontal",
          title.position = "top",
          title.hjust = 0
        )
      ) +
      theme(
        legend.position = "bottom",
        legend.justification = "right",
        legend.box.just = "right"
      )
  } else {
    p_all <- p_all +
      geom_point(
        colour = colours["mid"], 
        alpha = 0.6,
        size = ifelse( panel == "all", 8, 8)
      )
  }

  # -----------------------------
  # 10. PANEL B: WITHIN-LOCATION COMPARISONS
  # -----------------------------
  # Initialise plot and add the fitted model relationship
  p_location <- ggplot(
    data_location,
      aes(
        x = .data[[x]],
        y = .data[[y]]
      )
    ) +
    
    geom_abline( 
      intercept = fixef(model)["(Intercept)"],
      slope = fixef(model)[x],
      colour = "black",
      linetype = "dashed",
      alpha = 0.7
    )

  # -----------------------------
  # i. Add species-pair pointers, boxes, and logos
  # -----------------------------
  if (label_species_pair) {
    p_location <- p_location +
      geom_segment(
        data = labels_location,
        aes(
          x = .data[[x]],
          y = .data[[y]],
          xend = segment_xend,
          yend = box_y,
        ),
        inherit.aes = FALSE,
        linewidth = 0.3,
        alpha = 0.6,
        colour = colours["mid"]
      ) +
      geom_rect(
        data = labels_location,
        aes(
          xmin = box_xmin - 0.0001,
          xmax = box_xmax + 0.0001,
          ymin = box_ymin,
          ymax = box_ymax + 0.001
        ),
        inherit.aes = FALSE,
        fill = "white",
        colour = "grey45",
        linewidth = 0
      ) +
      ggimage::geom_image(
        data = labels_location,
        aes(
          x = species1_x,
          y = logo_y,
          image = link1
        ),
        inherit.aes = FALSE,
        size = 0.07
      ) +
      ggimage::geom_image(
        data = labels_location,
        aes(
          x = species2_x,
          y = logo_y,
          image = link2
        ),
        inherit.aes = FALSE,
        size = 0.07
      ) #+

      # Optional: species names
      # geom_text(
      #   data = labels_location,
      #   aes(
      #     x = species1_x,
      #     y = name_y - 0.0006,
      #     label = name1
      #   ),
      #   inherit.aes = FALSE,
      #   size = 3,
      #   fontface = "italic"

      # ) +
      # geom_text(
      #   data = labels_location,
      #   aes(
      #     x = species2_x,
      #     y = name_y - 0.0006,
      #     label = name2
      #   ),
      #   inherit.aes = FALSE,
      #   size = 3,
      #   fontface = "italic"
      # )
  }

  # -----------------------------
  # ii. Add model statistics and plot formatting
  # -----------------------------
  p_location <- p_location +
    annotate(
      "text",
      x = if (legend_bottom_right) {
        max(data_location[[x]], na.rm = TRUE)
      } else {
        min(range(data_location[[x]], na.rm = TRUE)) + 0.05
      },
      y = if (legend_bottom_right) {
        mean(range(data_location[[y]], na.rm = TRUE)) 
      } else {
        mean(range(data_location[[y]], na.rm = TRUE)) - 0.04
      },
      label = model_label,
      hjust = if (legend_bottom_right) 1 else 0.5,
      vjust = if (legend_bottom_right) 0 else -0.8,
      size = 6
    ) +
    labs(
      x = x_label,
      y = y_label,
      title = "Within Locations"
    ) +
    coord_cartesian(
      xlim = range(data_location[[x]], na.rm = TRUE) + c(-1, 1) * diff(range(data_location[[x]], na.rm = TRUE)) * 0.045,
      ylim = range(data_location[[y]], na.rm = TRUE) + c(-1, 1) * diff(range(data_location[[y]], na.rm = TRUE)) * 0.03,
      clip = "off"
    ) +
    paper_theme

  # -----------------------------
  # iii. Add points and optional continuous colour scale
  # -----------------------------
  if (!is.null(colour)) {
    p_location <- p_location +
      geom_point(
        aes(
          colour = .data[[colour]]
        ),
        alpha = 0.6,
        size = ifelse(panel == "all", 4, 8)
      ) + 
      scale_colour_gradientn(
        colours = unname(colours),
        name = colour_label,
        breaks = c(
          min(p_location$data[[colour]], na.rm = TRUE),
          (min(p_location$data[[colour]], na.rm = TRUE) + max(p_location$data[[colour]], na.rm = TRUE)) / 2,
          max(p_location$data[[colour]], na.rm = TRUE)
        ),
        labels = scales::label_number(accuracy = 0.01),
        guide = guide_colourbar(
          direction = "horizontal",
          title.position = "top",
          title.hjust = 0
        )
      ) +
      theme(
        legend.position = "bottom",
        legend.justification = "right",
        legend.box.just = "right"
      )
  } else {
    p_location <- p_location +
      geom_point(
        colour = colours["mid"],
        alpha = 0.6,
        size = ifelse(panel == "all", 4, 8)
      )
  }

  # -----------------------------
  # iv. Add location labels when requested
  # -----------------------------
  if (label_location) {
    p_location <- p_location +
      geom_text(
        data = labels_location,
        aes(
          x = box_x,
          y = ifelse(
            ri_one,
            box_ymax + 0.002,
            ifelse(
              box_y > .data[[y]],
              box_ymin + 0.005,   # annotation above point → location below
              box_ymax - 0.004   # annotation below point → location above
            )
          ),
          label = Location
        ),
        inherit.aes = FALSE,
        size = 6,
        colour = "black",
        fontface = "bold"
      )
  } else {
    p_location <- p_location
  }

  # -----------------------------
  # 10. Return the selected panel
  # -----------------------------
  if (panel == "all") {
    return(p_all)
  } else {
    return(p_location)
  }
}


# ============================================================
# FUNCTION: plot_fst_categories()
# ============================================================
# Description:
#   Calculate and compare pairwise FST values across three
#   categories of genetic differentiation:
#
#     1. Within species:
#        Comparisons between populations of the same species
#        sampled at different geographic locations.
#
#     2. Between sympatric species:
#        Comparisons between different species sampled at
#        the same geographic location.
#
#     3. Between species:
#        Comparisons between different species sampled at
#        different geographic locations.
#
#   FST values are calculated by aggregating the Weir and
#   Cockerham variance components across genomic windows.
#   The resulting distributions are displayed using violin
#   plots, boxplots and individual pairwise comparisons.
#
# Arguments:
#   df:
#     Data frame containing window-based pairwise FST
#     estimates and Weir and Cockerham variance components.
#     Expected columns include:
#       - pop1 and pop2: Population identifiers.
#       - wc_fst_a: Between-population variance component.
#       - wc_fst_b: Within-population variance component.
#       - wc_fst_c: Additional variance component.
#
#   location_levels:
#     Character vector specifying the geographic locations
#     to retain in the analysis
#     (default: c("hon", "bel", "boc", "pri", "arc",
#                 "bar", "flk", "gun", "qui")).
#
# Returns:
#   A ggplot object showing the distribution of pairwise
#   FST values across the three comparison categories.
#
#   Three supplementary tables are also generated internally:
#     - tableS3: Pairwise FST within species between locations.
#     - tableS4: Pairwise FST between sympatric species.
#     - tableS5: Pairwise FST between species, aggregated
#                across geographic locations.
#
# Notes:
#   FST values are calculated using the aggregated
#   Weir and Cockerham variance components:
#
#     FST = sum(A) / (sum(A) + sum(B) + sum(C))
#
#   Variance components are first summed across genomic
#   windows for each population comparison before calculating
#   the corresponding FST value.
#
#   Comparisons within the same species and at the same
#   geographic location are excluded.
#
#   Comparisons between different species and different
#   geographic locations are aggregated by species pair,
#   irrespective of geographic location.
#
#   Missing variance component values are excluded during
#   aggregation.
#
#   The supplementary tables are created but are not
#   currently returned or exported by the function.
#
#   Requires dplyr, ggplot2 and tidyr.
# ============================================================
plot_fst_categories <- function(
  df,
  location_levels = c(
    "hon", "bel", "boc", "pri", "arc",
    "bar", "flk", "gun", "qui")) {

  # -----------------------------
  # 1. Inspect input data
  # -----------------------------
  # Display the input data and the number of pairwise comparisons.
  print("ENTERED plot_fst_categories")
  print("Rows:")
  print(nrow(df))

  # -----------------------------
  # 2. Extract species and geographic locations
  # -----------------------------
  # Extract species identifiers and geographic location codes
  # from the population identifiers in pop1 and pop2.
  # Retain comparisons involving the selected geographic
  # locations and exclude comparisons between populations
  # of the same species sampled at the same location.
  df <- df %>%
    mutate(
      species1  = substr(pop1, 1, 3),
      species2  = substr(pop2, 1, 3),
      location1 = substr(pop1, 4, 6),
      location2 = substr(pop2, 4, 6)
    ) %>%
    filter(
      location1 %in% location_levels,
      location2 %in% location_levels,
      !(species1 == species2 & location1 == location2)
    )

  # -----------------------------
  # 3. Aggregate Weir and Cockerham FST components
  # -----------------------------
  # Sum the three variance components across genomic windows
  # for each unique population comparison.
  #
  # Aggregation is performed separately for each species and
  # geographic location combination.
  #
  # FST is subsequently calculated from the aggregated components:
  #
  #   FST = sum(A) / (sum(A) + sum(B) + sum(C))
  fst_population <- df %>%
    group_by(
      pop1,
      pop2,
      species1,
      species2,
      location1,
      location2
    ) %>%
    summarise(
      sum_a = sum(wc_fst_a, na.rm = TRUE),
      sum_b = sum(wc_fst_b, na.rm = TRUE),
      sum_c = sum(wc_fst_c, na.rm = TRUE),
      .groups = "drop"
    )

  # -----------------------------
  # 4. Identify within-species comparisons
  # -----------------------------
  # Retain comparisons between populations belonging to
  # the same species but sampled at different locations.
  fst_same_species <- fst_population %>%
      filter(
        species1 == species2,
        location1 != location2
      ) %>%
      mutate(
        comparison = "Within species"
      )

  # -----------------------------
  # 5. Identify between-species comparisons at the same location
  # -----------------------------
  # Retain comparisons between different species sampled
  # at the same geographic location.
  fst_same_location <- fst_population %>%
    filter(
      species1 != species2,
      location1 == location2
    ) %>%
    mutate(
      comparison = "Between sympatric species"
    )

  # -----------------------------
  # 6. Identify between-species comparisons across locations
  # -----------------------------
  # Retain comparisons between different species sampled
  # at different geographic locations.
  #
  # Standardise species pair ordering alphabetically to ensure
  # consistent identification of each species pair.
  #
  # Aggregate the variance components across all geographic
  # comparisons belonging to the same species pair.
  fst_species <- fst_population %>%
    filter(
      species1 != species2,
      location1 != location2
    ) %>%
    mutate(
      species_pair = ifelse(
        species1 < species2,
        paste(species1, species2, sep = " - "),
        paste(species2, species1, sep = " - ")
      )
    ) %>%
    group_by(species_pair) %>%
    summarise(
      sum_a = sum(sum_a, na.rm = TRUE),
      sum_b = sum(sum_b, na.rm = TRUE),
      sum_c = sum(sum_c, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      comparison = "Between species"
    )

  # -----------------------------
  # 7. Calculate pairwise FST values
  # -----------------------------
  # Calculate FST from the aggregated variance components
  # separately for each of the three comparison categories.
  fst_same_species <- fst_same_species %>%
    mutate(
      Fst = sum_a / (sum_a + sum_b + sum_c)
    )

  fst_same_location <- fst_same_location %>%
    mutate(
      Fst = sum_a / (sum_a + sum_b + sum_c)
    )

  fst_species <- fst_species %>%
    mutate(
      Fst = sum_a / (sum_a + sum_b + sum_c)
    )

  # -----------------------------
  # 8. Prepare supplementary tables
  # -----------------------------
  # TABLE S3: Pairwise FST within species between locations.
  # Extract species identifiers, geographic locations and
  # corresponding FST values, ordered by species and location.
  tableS3 <- fst_same_species %>%
    select(
      Species = species1,
      Location1 = location1,
      Location2 = location2,
      Fst
    ) %>%
    arrange(Species, Location1, Location2)

  # Optional export of Table S3 in LaTeX format. 
  # writeLines(
  #   knitr::kable(
  #     tableS3,
  #     format = "latex",
  #     booktabs = TRUE,
  #     digits = 4,
  #     row.names = FALSE,
  #     escape = TRUE 
  #   ),
  #   con = file.path(
  #     figure_path,
  #     "TableS3.tex"
  #   )
  # )

  # TABLE S4: Pairwise FST between sympatric species.
  # Standardise species ordering and extract geographic
  # location and corresponding FST values.
  tableS4 <- fst_same_location %>%
    mutate(
      Species1 = pmin(species1, species2),
      Species2 = pmax(species1, species2)
    ) %>%
    select(
      Location = location1,
      Species1,
      Species2,
      Fst
    ) %>%
    arrange(Location, Species1, Species2)

  # Optional export of Table S4 in LaTeX format.  
  # writeLines(
  #   knitr::kable(
  #     tableS4,
  #     format = "latex",
  #     booktabs = TRUE,
  #     digits = 4,
  #     row.names = FALSE,
  #     escape = TRUE
  #   ),
  #   con = file.path(
  #     figure_path,
  #     "TableS4.tex"
  #   )
  # )

  # TABLE S5: Pairwise FST between species regardless of location.
  # Extract species pairs and their corresponding aggregated
  # FST values, ordered alphabetically by species pair.
  tableS5 <- fst_species %>%
    select(
      Species_pair = species_pair,
      Fst
    ) %>%
    arrange(Species_pair)

  # Optional export of Table S5 in LaTeX format.  
  # writeLines(
  #   knitr::kable(
  #     tableS5,
  #     format = "latex",
  #     booktabs = TRUE,
  #     digits = 4,
  #     row.names = FALSE,
  #     escape = TRUE
  #   ),
  #   con = file.path(
  #     figure_path,
  #     "TableS5.tex"
  #   )
  # )

  # -----------------------------
  # 9. Combine FST values for plotting
  # -----------------------------
  # Combine the FST estimates from the three comparison
  # categories into a single data frame.
  # Define the factor levels to ensure the desired ordering
  # of comparison categories in the final plot.
  fst_plot <- bind_rows(
      fst_same_species %>%
        select(comparison, Fst),

      fst_same_location %>%
        select(comparison, Fst),

      fst_species %>%
        select(comparison, Fst)
    ) %>%
      mutate(
        comparison = factor(
          comparison,
          levels = c(
            "Within species",
            "Between sympatric species",
            "Between species"
          )
        )
      )

  # -----------------------------
  # 10. Build FST distribution plot
  # -----------------------------
  # Display the distribution of pairwise FST values for
  # each comparison category.
  # Individual points represent pairwise comparisons,
  # violin plots show the distributions, and boxplots
  # summarise their central tendency and variability.
  ggplot(
    fst_plot,
    aes(
      x = comparison,
      y = Fst,
      fill = comparison
    )
  ) +
  # Individual pairwise comparisons
  geom_jitter(
    aes(colour=comparison),
    width = 0.08,
    size = 2,
    alpha = 0.6
  ) +
  # Display the distribution of FST values using violin plots.
  geom_violin(
    trim = FALSE,
    alpha = 0.7,
    colour = "black"
  ) +
  # Add boxplots to summarise the FST distributions.
  geom_boxplot(
    width = 0.06,
    outlier.shape = NA,
    linewidth = 0.3
  ) +
  # Indicate the mean FST value using white diamond-shaped points.
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 23,
    size = 3,
    fill = "white",
    colour = "black"
  ) +
  # Assign fill colours to the three comparison categories.  
  scale_fill_manual(
    values = c(
      "Within species" = "#64CAD0",
      "Between sympatric species" = "#D06495",
      "Between species" = "#D09F64"
    )
  ) +
  # Assign corresponding colours to individual observations.
  scale_colour_manual(
    values = c(
      "Within species" = "#1b4042ff",
      "Between sympatric species" = "#5b2a40ff",
      "Between species" = "#4e3a21ff"
    )
  ) +
  labs(
    x = NULL,
    y = expression(Pairwise~F[ST])
  ) +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      size = 11
    ),
    axis.text.y = element_text(
      size = 11
    ),
    axis.title.y = element_text(
      size = 30
    )
  )
}


# ============================================================
# FUNCTION: plot_permanova_permdisp()
# ============================================================
# Description:
#   Generate a symmetric pairwise comparison plot combining
#   PERMANOVA and PERMDISP results for all species or
#   geographic location pairs.
#
#   Each pairwise comparison is represented by a point
#   whose colour and shape indicate the significance
#   of the PERMANOVA and PERMDISP tests.
#
#   The plot displays only one triangle of the comparison
#   matrix to avoid redundant information, while preserving
#   the symmetry of pairwise comparisons.
#
# Arguments:
#   pair_file:
#     Path to the CSV file containing pairwise PERMANOVA
#     and PERMDISP results.
#     Must include the columns:
#       - spc1, spc2: Names of the two groups compared.
#       - n_spc1, n_spc2: Number of samples in each group.
#       - permanova_teststat: PERMANOVA test statistic.
#       - permanova_corr_pval: Corrected PERMANOVA p-value.
#       - permadisp_teststat: PERMDISP test statistic.
#       - permadisp_corr_pval: Corrected PERMDISP p-value.
#
#   species_col:
#     Species metadata table. Currently retained as an
#     argument but not used in the plotting procedure.
#
#   geo_map:
#     Data frame containing geographic location information.
#     Must include the columns "Locations" and "geo".
#     Used to identify the geographic location associated
#     with the input file.
#
#   color_by:
#     Defines the type of pairwise comparison:
#     "species" compares species within a geographic location,
#     while "location" compares geographic locations
#     within a species.
#
#   params_legend:
#     Position of the plot legend (e.g. "right", "bottom",
#     "left", "top" or "none").
#
# Returns:
#   A list containing two elements:
#     $plot:
#       Annotated ggplot object displaying the symmetric
#       pairwise PERMANOVA and PERMDISP comparisons.
#
#     $data:
#       Filtered data frame containing the original
#       pairwise comparisons and corrected p-values.
#
# Notes:
#   Comparisons are retained only when both groups contain
#   more than four samples (at least five individuals).
#
#   Duplicate comparisons in opposite directions are removed
#   before constructing the symmetric comparison matrix.
#
#   Pairwise comparisons are classified into four categories:
#     - diff_withinvar: Significant PERMANOVA and PERMDISP.
#     - struct: Significant PERMANOVA but non-significant PERMDISP.
#     - sim_withinvar: Non-significant PERMANOVA but significant PERMDISP.
#     - no: Neither test is significant.
#
#   The significance threshold is set at p = 0.05,
#   with an additional distinction at p = 0.01.
#
#   Only the lower triangle of the comparison matrix
#   is displayed to avoid showing each comparison twice.
#
#   The plot title is determined from the input filename
#   and the selected comparison mode.
#
#   Geographic titles are annotated with panel labels
#   for Belize, Panama, Honduras and Puerto Rico.
# ============================================================
plot_permanova_permdisp <- function(pair_file, species_col, geo_map, color_by = "species", params_legend = "none") {

  # -----------------------------
  # 1. Load and filter pairwise results
  # -----------------------------
  # Read pairwise PERMANOVA and PERMDISP results.
  # Retain only the test statistics and corrected p-values
  # needed for downstream classification.
  # Exclude comparisons where either group contains
  # fewer than five individuals.
  pair_table2 <- read.table(file = pair_file, sep = ",", header = TRUE) %>%
    select(spc1, spc2, n_spc1, n_spc2, permanova_teststat, permanova_corr_pval, permadisp_teststat, permadisp_corr_pval) %>%
    filter(n_spc1 > 4 & n_spc2 > 4) %>%
    select(-n_spc1, -n_spc2)
      
  # Stop if no comparisons remain after filtering.    
  if(nrow(pair_table2) == 0) return(NULL)

  # -----------------------------
  # 2. Remove duplicate comparisons
  # -----------------------------
  # Standardize the order of group names so that each
  # pairwise comparison has a unique representation,
  # regardless of the original comparison direction.
  pair_table2 <- pair_table2 %>%
    mutate(
      pair1 = pmin(spc1, spc2),
      pair2 = pmax(spc1, spc2)
    ) %>%
    distinct(
      pair1,
      pair2,
      .keep_all = TRUE
    ) %>%
    select(
      spc1 = pair1,
      spc2 = pair2,
      permanova_teststat,
      permanova_corr_pval,
      permadisp_teststat,
      permadisp_corr_pval
    )

  # -----------------------------
  # 3. Prepare data for plotting
  # -----------------------------
  # Reload the pairwise results and retain only group names
  # and corrected p-values, which are required to classify
  # the significance of each comparison.
  pair_table <- read.table(file = pair_file, sep = ",", header = TRUE) %>%
    select(spc1, spc2, n_spc1, n_spc2, permanova_corr_pval, permadisp_corr_pval) %>%
    filter(n_spc1 > 4 & n_spc2 > 4) %>%

  # Stop if no comparisons remain after filtering.    
  if(nrow(pair_table) == 0) return(NULL)

  # -----------------------------
  # 4. Create symmetric comparison table
  # -----------------------------
  # Duplicate each comparison by reversing the order
  # of the two groups.
  # This creates a symmetric dataset for matrix plotting.
  df_sym <- rbind(
      pair_table,
      data.frame(
        spc1 = pair_table$spc2,
        spc2 = pair_table$spc1,
        permanova_corr_pval = pair_table$permanova_corr_pval,
        permadisp_corr_pval = pair_table$permadisp_corr_pval
      )
    ) %>%
    mutate(
      # Classify PERMANOVA p-values into significance levels.      
      permanova_cat = case_when(
        permanova_corr_pval <= 0.01 ~ "<= 0.01",
        permanova_corr_pval <= 0.05 ~ "<= 0.05",
        permanova_corr_pval > 0.05  ~ "not significant"
      ),
      # Classify PERMDISP p-values into significance levels.        
      permadisp_cat = case_when(
        permadisp_corr_pval <= 0.01 ~ "<= 0.01",
        permadisp_corr_pval <= 0.05 ~ "<= 0.05",
        permadisp_corr_pval > 0.05  ~ "not significant"
      )
    )

  # -----------------------------
  # 5. Classify pairwise comparisons
  # -----------------------------
  # Combine PERMANOVA and PERMDISP results to distinguish
  # differences in group composition from differences
  # in within-group dispersion.
  df_sig <- df_sym %>%
    mutate(
      category = case_when(
        permanova_corr_pval <= 0.05 & permadisp_corr_pval <= 0.05 ~ "diff_withinvar",
        permanova_corr_pval <= 0.05 & permadisp_corr_pval > 0.05  ~ "struct",
        permanova_corr_pval > 0.05  & permadisp_corr_pval <= 0.05 ~ "sim_withinvar",
        permanova_corr_pval > 0.05  & permadisp_corr_pval > 0.05  ~ "no"
      )
    )
    
  # -----------------------------
  # 6. Reshape data into a comparison matrix
  # -----------------------------
    # Convert the classified pairwise comparisons into a
  # wide-format matrix, with one group per row and column.
  # Each cell represents the relationship between two groups.
  sig_pair <- dcast(as.data.table(df_sig), spc1 ~ spc2, value.var = "category")
    
  # -----------------------------
  # 7. Keep lower triangle only
  # -----------------------------
  # Identify all comparison columns, excluding the first
  # column containing the row group names.  
  cols_to_modify <- setdiff(names(sig_pair), "spc1")

  # Convert the comparison columns into a matrix.
  sig_pair_mat <- as.matrix(sig_pair[, ..cols_to_modify])
    
  # Remove the upper triangle to avoid displaying
  # each pairwise comparison twice.
  sig_pair_mat[upper.tri(sig_pair_mat)] <- NA

  # Replace the original comparison columns with the
  # modified matrix containing only the lower triangle.
  sig_pair[, (cols_to_modify) := as.data.table(sig_pair_mat)]

  # -----------------------------
  # 8. Reshape matrix for plotting
  # -----------------------------
  # Convert the matrix from wide to long format,
  # allowing each pairwise comparison to be represented
  # as an individual point in the plot.
  sig_pair_melt <- melt(sig_pair, id.vars = "spc1")


  # -----------------------------
  # 9. Build pairwise comparison plot
  # -----------------------------
  # Display pairwise relationships using points.
  # Point colours and shapes represent the combined
  # PERMANOVA and PERMDISP significance categories.
  p_allLoc <- ggplot(sig_pair_melt) +
    geom_point(aes(x = spc1, y = variable, color = value, shape = value), size = 10) +
    
    # Define point shapes and legend labels for each category.        
    scale_shape_manual(
      name = "permanova & permadisp\np-values",
      breaks = c("struct", "diff_withinvar", "no"),
      labels = c(
          expression(atop(""<="0.05" ~ "&" ~ "">="0.05", "structure evidence")),
          expression(atop(""<="0.05" ~ "&" ~ " "<="0.05", "within group variation")),
          expression(atop("">"0.05" ~ "&" ~ "">"0.05", "no structure"))
      ),
      values = c(19,21,18)
    ) +
    # Define point colours and corresponding legend labels.        
    scale_colour_manual(
      name = "permanova & permadisp\np-values",
      breaks = c("struct", "diff_withinvar", "no"),
      labels = c(
          expression(atop(""<="0.05" ~ "&" ~ "">="0.05", "structure evidence")),
          expression(atop(""<="0.05" ~ "&" ~ " "<="0.05", "within group variation")),
          expression(atop("">"0.05" ~ "&" ~ "">"0.05", "no structure"))
      ),
      values = c("#FFB055", "#FE7309", "#D0210D")
    ) +
    scale_y_discrete(position = "right") +
    labs(x = "", y = "") +
    theme_minimal() +
    theme(
      legend.position = params_legend,
      legend.direction = "vertical",
      legend.box = "horizontal",
      legend.text = element_text(size = 13, margin = margin(0, 53, 0, 0)),
      legend.title = element_text(size = 16),
      legend.key.height = unit(1.5, 'cm'),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      plot.margin = margin(0,5,0,0),
      axis.text.x = element_text(angle = 0, size = 16),
      axis.text.y = element_text(size = 16),
      axis.ticks.x = element_blank(),
      axis.ticks.y = element_blank(),
      aspect.ratio = 1
    )

  # -----------------------------
  # 10. Determine plot title
  # -----------------------------
  # Extract the geographic or species code from the input
  # filename to identify the dataset represented by the plot.
  print(pair_file)

  if(color_by == "species"){
    # Extract the geographic code from the filename
    # and match it to the corresponding location name.      
    geo_val <- substr(pair_file, nchar(pair_file) - 19 + 1, nchar(pair_file) - 17 + 1)
    print(geo_val)
    title_val <- if(length(geo_val) == 1) geo_map$Locations[geo_map$geo == geo_val] else ""
    
    # Assign panel labels to the corresponding locations.      
    if (length(title_val) == 1 && title_val=="Panama") {
      title_val <- "(b) Panama"
    } else if (length(title_val) == 1 && title_val=="Belize") {
      title_val <- "(a) Belize"
    } else if (length(title_val) == 1 && title_val=="Honduras") {
      title_val <- "(c) Honduras"
    } else if (length(title_val) == 1 && title_val=="Puerto Rico") {
      title_val <- "(d) Puerto Rico"
    } else {
      title_val <- ""
    }
  } else if(color_by == "location"){
    # Extract the species code from the filename.
    # Species-based title annotation is currently disabled.      
    species_val <- substr(pair_file, nchar(pair_file) - 19 + 1, nchar(pair_file) - 17 + 1)
    print(species_val)
    title_val <- "" #if (length(species_val) == 1) paste0("H. ", species_col$Species[species_col$spec == species_val]) else ""
  }

  print(title_val)

  # -----------------------------
  # 11. Annotate plot with title
  # -----------------------------
  # Add the location title above the comparison matrix.
  # The title is left-aligned and displayed in bold.
  p_annot <- annotate_figure(
    p_allLoc,
    top = text_grob(title_val, color = "black", face = "bold", size = 30, x = unit(0, "lines"), vjust=0, hjust=0)#, fig.lab.pos = "top.left"
  )

  return(
    list(
      plot = p_annot,
      data = pair_table
    )
  )    
}


# ============================================================
# FUNCTION: create_permanova_table()
# ============================================================
# Description:
#   Create a summary table of pairwise PERMANOVA and PERMDISP
#   results across selected datasets.
#
#   The function processes three types of datasets:
#     - Location-specific datasets (bel, boc, hon, pri):
#       comparisons between species within locations.
#     - All dataset (all):
#       comparisons between species across all locations.
#     - Species-specific datasets (pue, nig, uni):
#       comparisons between locations within species.
#
#   For each valid comparison, the function extracts the
#   PERMANOVA and PERMDISP test statistics and adjusted
#   p-values, formats species and location names, and combines
#   the results into a single table.
#
# Arguments:
#   - base_path   : Root directory containing the population
#                   genetics results and PERMANOVA files.
#   - species_info: Data frame containing species metadata,
#                   with columns:
#                     - spec    : Three-letter species code.
#                     - Species : Full species name.
#   - geo_table   : Data frame containing geographic metadata,
#                   with columns:
#                     - geo       : Three-letter location code.
#                     - Locations : Full location name.
#   - output_file : Path and filename for the output CSV file.
#                   Defaults to "TableS7.csv".
#
# Returns:
#   An invisible data frame containing the combined
#   PERMANOVA and PERMDISP results with the following columns:
#     - Dataset                : Dataset identifier.
#     - Comparison             : Species or location comparison.
#     - PERMANOVA_F            : PERMANOVA test statistic.
#     - PERMANOVA_p_adjusted   : Adjusted PERMANOVA p-value.
#     - PERMDISP_F             : PERMDISP test statistic.
#     - PERMDISP_p_adjusted    : Adjusted PERMDISP p-value.
#
#   The table is also written to the CSV file specified by
#   output_file.
#
# Notes:
#   - Location-specific datasets are read from:
#       base_path/2_popgen/byLOC/permanova_results/
#   - The all dataset is read from:
#       base_path/2_popgen/byALL/permanova_results/
#   - Species-specific datasets are read from:
#       base_path/2_popgen/bySPC/permanova_results/
#   - Only comparisons where both groups contain more than
#     four individuals are retained.
#   - Duplicate pairwise comparisons are removed by sorting
#     the two population identifiers and retaining one
#     occurrence of each pair.
#   - Species names are extracted using the first three
#     characters of population identifiers and matched
#     against species_info.
#   - Location names are matched against geo_table.
#   - If a species or location lookup fails, the original
#     three-letter code is retained.
#   - All four statistical result columns are rounded to
#     three decimal places.
#   - Requires: dplyr (bind_rows, mutate), and base R.
# ============================================================
create_permanova_table <- function(
  base_path,
  species_info,
  geo_table,
  output_file = "TableS7.csv") {

  # -----------------------------
  # 1. Define datasets to include
  # -----------------------------
  # Datasets containing species comparisons within locations
  location_datasets <- c("bel", "boc", "hon", "pri")

  # Datasets containing location comparisons within species  
  species_datasets  <- c("pue", "nig", "uni")

  # Combine all dataset identifiers in processing order
  datasets <- c(
      "bel",
      "boc",
      "hon",
      "pri",
      "all",
      "pue",
      "nig",
      "uni"
  )

  # -----------------------------
  # 2. Helper: Find PERMANOVA/PERMDISP result file
  # -----------------------------
  # Return the appropriate result-file path depending on
  # whether the dataset represents all locations, a specific
  # location, or a specific species
  get_perm_file <- function(dat) {

    if (dat == "all") {
      # Fixed result-file path for the all dataset
      file.path(
          base_path,
          "2_popgen",
          "byALL",
          "permanova_results",
          "all.lm.pairwise.csv"
      )

    } else if (dat %in% location_datasets) {
      # Find the result file corresponding to a location
      files <- list.files(
        file.path(
            base_path,
            "2_popgen",
            "byLOC",
            "permanova_results"
        ),
        pattern = paste0("^", dat, ".*\\.csv$"),
        full.names = TRUE
      )

      # Stop if no matching result file is found
      if (length(files) == 0) {
          stop("No PERMANOVA file found for dataset: ", dat)
      }

      # Use the first matching file
      files[1]

    } else if (dat %in% species_datasets) {
      # Find the result file corresponding to a species
      files <- list.files(
          file.path(
              base_path,
              "2_popgen",
              "bySPC",
              "permanova_results"
          ),
          pattern = paste0("^", dat, ".*\\.csv$"),
          full.names = TRUE
      )

      # Stop if no matching result file is found
      if (length(files) == 0) {
          stop("No PERMANOVA file found for dataset: ", dat)
      }

      # Use the first matching file
      files[1]

    } else {
      # Stop if the dataset identifier is not recognised
      stop("Unknown dataset: ", dat)
    }
  }

  # -----------------------------
  # 3. Helper: Read and prepare one PERMANOVA/PERMDISP file
  # -----------------------------
  read_perm_file <- function(perm_file) {
    # Read the result file without modifying column names    
    dat <- read.csv(
        perm_file,
        header = TRUE,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )

    # Define the columns required for the summary table
    required_cols <- c(
        "spc1",
        "spc2",
        "n_spc1",
        "n_spc2",
        "permanova_teststat",
        "permanova_corr_pval",
        "permadisp_teststat",
        "permadisp_corr_pval"
    )

    # Check whether all required columns are present
    missing_cols <- setdiff(
        required_cols,
        names(dat)
    )

    # Stop if any required columns are missing
    if (length(missing_cols) > 0) {
        stop(
            "Missing columns in ",
            basename(perm_file),
            ": ",
            paste(missing_cols, collapse = ", ")
        )
    }

    # Retain only the columns needed for the summary
    dat <- dat[, required_cols]

    # Exclude comparisons where either group has fewer
    # than five individuals
    dat <- dat[
      dat$n_spc1 > 4 &
      dat$n_spc2 > 4,
      ,
      drop = FALSE
    ]

    # Return NULL if no comparisons remain after filtering
    if (nrow(dat) == 0) {
      return(NULL)
    }

    # Sort the two population identifiers within each pair
    # to ensure that A vs B and B vs A are treated as the
    # same comparison
    dat$pair1 <- pmin(
      dat$spc1,
      dat$spc2
    )

    dat$pair2 <- pmax(
        dat$spc1,
        dat$spc2
    )

    # Retain only the first occurrence of each unique pair
    dat <- dat[
        !duplicated(
            dat[, c("pair1", "pair2")]
        ),
        ,
        drop = FALSE
    ]

    # Replace the original population identifiers with
    # their consistently ordered pair identifiers
    dat$spc1 <- dat$pair1
    dat$spc2 <- dat$pair2

    # Remove the temporary pair-identification columns
    dat[, c("pair1", "pair2")] <- NULL

    dat
  }

  # -----------------------------
  # 4. Helper: retrieve species name
  # -----------------------------
  # Extract the three-letter species code from a population
  # identifier and match it to the full species name
  get_species_name <- function(x) {

    # Return NA for missing or empty identifiers
    if (length(x) == 0 || is.na(x)) {
      return(NA_character_)
    }

    # Extract species code from the first three characters
    species_code <- substr(x, 1, 3)

    # Look up the corresponding full species name
    name <- species_info$Species[
      species_info$spec == species_code
    ]

    # If lookup fails, retain the 3-letter code
    if (length(name) == 0 || is.na(name[1])) {
      return(species_code)
    }

    name[1]
  }

  # -----------------------------
  # 5. Helper: retrieve location name
  # -----------------------------
  # Match a location identifier to its full geographic name
  get_location_name <- function(x) {

    # Return NA for missing or empty identifiers
    if (length(x) == 0 || is.na(x)) {
        return(NA_character_)
    }

    # Match the location code against geo_table
    name <- geo_table$Locations[
        geo_table$geo == x
    ]

    # If lookup fails, retain 3-letter code
    if (length(name) == 0 || is.na(name[1])) {
        return(x)
    }

    name[1]
  }

  # -----------------------------
  # 6. Helper: create formatted comparison rows for one dataset
  # -----------------------------
  make_rows <- function(
      dat,
      dataset_name,
      comparison_type) {

    # Return NULL if there are no valid comparisons
    if (is.null(dat) || nrow(dat) == 0) {
        return(NULL)
    }

    # Initialise a list to store one output row per comparison
    output <- vector(
        "list",
        nrow(dat)
    )

    # Process each pairwise comparison
    for (i in seq_len(nrow(dat))) {
        spc1 <- dat$spc1[i]
        spc2 <- dat$spc2[i]

      # ----------------------------------------------------
      # Between-species comparisons
      # ----------------------------------------------------
      if (comparison_type == "species") {
        # Convert population identifiers to species names
        species1 <- get_species_name(spc1)
        species2 <- get_species_name(spc2)

        # Format the comparison using the genus abbreviation
        comparison <- paste0(
            "H. ",
            species1,
            " vs. H. ",
            species2
        )

      # ----------------------------------------------------
      #  Between-location comparisons within species
      # ----------------------------------------------------
      } else {
        # Convert population identifiers to location names
        location1 <- get_location_name(spc1)
        location2 <- get_location_name(spc2)

        # Format the comparison using location names
        comparison <- paste0(
            location1,
            " vs. ",
            location2
        )
      }

      # ----------------------------------------------------
      # Store comparison results
      # ----------------------------------------------------
      # Create one output row containing the dataset,
      # formatted comparison, and statistical results
      output[[i]] <- data.frame(

          Dataset = dataset_name,

          Comparison = comparison,

          PERMANOVA_F =
              as.numeric(
                  dat$permanova_teststat[i]
              ),

          PERMANOVA_p_adjusted =
              as.numeric(
                  dat$permanova_corr_pval[i]
              ),

          PERMDISP_F =
              as.numeric(
                  dat$permadisp_teststat[i]
              ),

          PERMDISP_p_adjusted =
              as.numeric(
                  dat$permadisp_corr_pval[i]
              ),

          stringsAsFactors = FALSE
      )
    }

    bind_rows(output)
  }

  # -----------------------------
  # 7. Process all datasets
  # -----------------------------
  # Initialise a list to store the results for each dataset
  all_tables <- list()

  # Loop through all requested datasets
  for (dat in datasets) {
    message("Processing PERMANOVA: ", dat)

    # Identify the corresponding result file
    perm_file <- get_perm_file(dat)

    # Skip datasets for which the result file does not exist
    if (!file.exists(perm_file)) {

        warning(
            "PERMANOVA file does not exist: ",
            perm_file
        )

        next
    }

    # Read and filter the PERMANOVA/PERMDISP results
    dat_table <- read_perm_file(
        perm_file
    )

    # Skip datasets without valid comparisons
    if (
        is.null(dat_table) ||
        nrow(dat_table) == 0
    ) {

        warning(
            "No valid comparisons for dataset: ",
            dat
        )

        next
    }

    # Determine type of comparison
    if (
      dat %in% location_datasets ||
      dat == "all"
    ) {
      comparison_type <- "species"
    } else {
      comparison_type <- "location"
    }
    
    # Format and store dataset results
    all_tables[[dat]] <- make_rows(
        dat = dat_table,
        dataset_name = dat,
        comparison_type = comparison_type
    )
  }

  # -----------------------------
  # 8. Combine results from all datasets
  # -----------------------------
  table <- bind_rows(all_tables)

  # -----------------------------
  # 9. Round statistical values
  # -----------------------------
  table <- table %>%
    mutate(
      PERMANOVA_F = round(
          PERMANOVA_F,
          3
      ),
      PERMANOVA_p_adjusted = round(
          PERMANOVA_p_adjusted,
          3
      ),

      PERMDISP_F = round(
          PERMDISP_F,
          3
      ),
      PERMDISP_p_adjusted = round(
          PERMDISP_p_adjusted,
          3
      )
    )

  # -----------------------------
  # 10. Write summary table as CSV
  # -----------------------------
  # Export the combined results without row names
  write.csv(
      table,
      file = output_file,
      row.names = FALSE
  )

  # Report the output file location
  message(
      "PERMANOVA/PERMDISP table written to: ",
      output_file
  )

  # Return summary table invisibly  
  invisible(table)
}


# ============================================================
# FUNCTION: plot_genome_fst()
# ============================================================
# Description:
#   Generate a genome-wide FST plot showing genetic
#   differentiation across linkage groups.
#
#   Each point represents an FST value calculated for a
#   genomic window, positioned according to its genome-wide
#   coordinate. Vertical lines indicate boundaries between
#   linkage groups, while linkage group labels are displayed
#   along the top axis.
#
# Arguments:
#   fst:
#     Data frame containing window-based FST estimates.
#     Expected columns include genome_pos and the selected
#     FST column.
#
#   chromosome_info:
#     Data frame containing linkage group information,
#     including chromosome offsets (offset), centre
#     positions (centre) and linkage group identifiers
#     (chr_number).
#
#   percentile:
#     Percentile used to calculate the FST threshold for
#     identifying highly differentiated genomic windows
#     (default: 0.99).
#
#   fst_column:
#     Name of the column containing FST estimates
#     (default: "weight_fst").
#
# Returns:
#   A ggplot object showing genome-wide FST values across
#   linkage groups, with linkage group boundaries and labels.
#
# Notes:
#   The FST threshold is calculated using the specified
#   percentile, excluding missing values.
#
#   Genomic windows exceeding this threshold are flagged
#   as outliers in the input data frame.
#
#   Outlier points are not currently highlighted separately
#   in the plot, but the corresponding colour scale is
#   available in the commented-out code.
#
#   Requires dplyr and ggplot2.
# ============================================================
plot_genome_fst <- function(
  fst,
  chromosome_info,
  percentile = 0.99,
  fst_column = "weight_fst") {

  # -----------------------------
  # 1. Inspect input data
  # -----------------------------
  # Display the FST data and linkage group information.
  print(fst)
  print(chromosome_info)

  # -----------------------------
  # 2. Calculate FST threshold and identify outliers
  # -----------------------------
  # Calculate the selected percentile of FST values,
  # excluding missing observations.
  fst_threshold <- quantile(
    fst[[fst_column]],
    probs = percentile,
    na.rm = TRUE
  )

  # Flag genomic windows with FST values above the threshold.
  fst <- fst %>%
    mutate(
      outlier = .data[[fst_column]] > fst_threshold
    )

  # -----------------------------
  # 3. Build genome-wide FST plot
  # -----------------------------
  # Display FST values according to their genome-wide
  # positions and indicate boundaries between linkage groups.
  ggplot(
    fst,
    aes(
      x = genome_pos,
      y = .data[[fst_column]]#,
      # colour = outlier
    )
  ) +
  geom_point(
    size = 0.3,
    alpha = 0.5
  ) +
  # Add vertical lines indicating linkage group boundaries.
  geom_vline(
    data = chromosome_info %>% filter(offset > 0),
    aes(xintercept = offset),
    linewidth = 0.3,
    colour = "grey70"
  ) +
  # Highlight outlier windows if required. 
  # scale_colour_manual(
  #   values = c("FALSE" = "black", "TRUE" = "red"),
  #   guide = "none"
  # ) +
  # Display linkage group identifiers at their centre positions.  
  scale_x_continuous(
    breaks = chromosome_info$centre,
    labels = chromosome_info$chr_number,
    position = "top",
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  theme_classic() +
  theme(
    axis.title.x.top = element_text(size = 27),
    axis.title.y = element_text(size = 27),
    axis.text = element_text(size = 16),
    axis.title.x.bottom = element_blank()
  ) +    
  labs(
    x = "Linkage Groups",
    y = expression(F[ST])
  )
}


# ============================================================
# FUNCTION: add_genome_position()
# ============================================================
# Description:
#   Calculate cumulative genome-wide positions for genomic
#   windows across linkage groups.
#
#   Each linkage group is assigned an offset corresponding to
#   the cumulative length of all preceding linkage groups.
#   This allows genomic windows to be positioned along a
#   continuous genome-wide coordinate system.
#
# Arguments:
#   df:
#     Data frame containing genomic window information.
#     Expected columns include chromosome, window_pos_1
#     and window_pos_2, representing the linkage group
#     and the start and end positions of each window.
#
# Returns:
#   A list containing two elements:
#
#   data:
#     Original data frame with an additional genome_pos
#     column representing the midpoint of each genomic
#     window in genome-wide coordinates.
#
#   chromosomes:
#     Data frame containing linkage group information,
#     including:
#       - chr_length: Length of each linkage group.
#       - offset: Cumulative starting position of each
#                 linkage group.
#       - centre: Centre position of each linkage group
#                 on the genome-wide coordinate axis.
#       - chr_number: Numeric linkage group identifier.
#
# Notes:
#   Linkage groups are ordered numerically according to
#   the numbers extracted from their chromosome identifiers.
#
#   Linkage group lengths are calculated using the maximum
#   value of window_pos_2.
#
#   The genome-wide position of each window is calculated
#   using the midpoint of its start and end positions,
#   adjusted by the corresponding linkage group offset.
#
#   Requires dplyr.
# ============================================================
add_genome_position <- function(df) {

  # -----------------------------
  # 1. Calculate linkage group information
  # -----------------------------
  # Determine the length of each linkage group and calculate
  # its cumulative offset along the genome-wide coordinate axis.  
  chromosome_info <- df %>%
    mutate(chromosome = as.character(chromosome)) %>%
    group_by(chromosome) %>%
    summarise(
      chr_length = max(window_pos_2, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(as.numeric(gsub("[^0-9]", "", chromosome))) %>%
    mutate(
      # Calculate the cumulative starting position of each linkage group.      
      offset = lag(cumsum(chr_length), default = 0),
      # Calculate the centre position of each linkage group.      
      centre = offset + chr_length / 2,
      # Extract the numeric linkage group identifier.      
      chr_number = as.numeric(gsub("[^0-9]", "", chromosome))
    )

  # -----------------------------
  # 2. Calculate genome-wide window positions
  # -----------------------------
  # Add the corresponding linkage group offset to the midpoint
  # of each genomic window to obtain its genome-wide position.  
  df <- df %>%
    mutate(chromosome = as.character(chromosome)) %>%
    left_join(
      chromosome_info %>%
        select(chromosome, offset),
      by = "chromosome"
    ) %>%
    mutate(
      genome_pos = (window_pos_1 + window_pos_2) / 2 + offset
    )

  # -----------------------------
  # 3. Return results
  # -----------------------------
  # Return the updated genomic data and linkage group information.
  list(
    data = df,
    chromosomes = chromosome_info
  )
}


# ============================================================
# FUNCTION: make_summary_by_location()
# ============================================================
# Description:
#   Summarize the number of samples belonging to each category
#   (species) at each geographic location.
#
#   Calculate the total number of samples per location and
#   derive a scaled radius value, which can be used to control
#   the size of graphical elements (e.g. pie charts).
#
#   Merge the summary table with geographic coordinates
#   from the location metadata.
#
# Arguments:
#   sample_data:
#     Data frame containing sample-level information.
#     Must include the columns:
#       - geo: geographic location code.
#       - spec: species or category code.
#
#   location_data:
#     Data frame containing geographic location metadata.
#     Must include the columns:
#       - geo: geographic location code.
#       - Locations: full location name.
#       - coord_N.x: latitude or north coordinate.
#       - coord_W.x: longitude or west coordinate.
#
#   scale_factor:
#     Numeric scaling factor used to calculate the radius
#     from the total sample count.
#     Default is 0.9.
#
# Returns:
#   A data frame with one row per location, containing:
#     - Counts of samples for each species/category.
#     - Total number of samples per location.
#     - Scaled radius value.
#     - Geographic coordinates.
#
# Notes:
#   Locations are matched using the geographic code (geo).
#   Locations without matching metadata may have missing
#   location names or coordinates.
#
#   The radius is calculated as log10(total) multiplied
#   by the supplied scale_factor.
#
#   Although Color is mentioned in the input description,
#   the current function does not merge or use color metadata.
# ============================================================
make_summary_by_location <- function(sample_data, location_data, scale_factor = 0.9) {

  # -----------------------------
  # 1. Add location names to sample data
  # -----------------------------
  # Join the sample-level data with the location metadata
  # to associate each geographic code with its full location name.
  sample_data <- sample_data %>%
    left_join(location_data %>% select(geo, Locations), by = "geo")
  
  # -----------------------------
  # 2. Count samples per species and location
  # -----------------------------
  # Reshape the sample data into a wide format, with one row
  # per location and one column per species/category.
  # Each cell contains the number of samples belonging
  # to that species at the corresponding location.
  # Missing combinations are filled with zero.
  summary_dat <- dcast(
      sample_data,
      Locations ~ spec,
      fill = 0,
      value.var = "spec",
      fun.aggregate = length
    ) %>%
    # Calculate the total number of samples across all
    # species/categories for each location.  
    mutate(
      total = rowSums(across(-Locations)),
      radius = log10(total) * scale_factor
    )
  
  # -----------------------------
  # 3. Add geographic coordinates
  # -----------------------------
  # Join the summary table with the location metadata
  # to add the geographic coordinates associated with
  # each location.
  summary_dat <- summary_dat %>%
    left_join(
      location_data %>% select(Locations, coord_N.x, coord_W.x),
      by = "Locations"
    )
  
  return(summary_dat)
}


# ============================================================
# FUNCTION: custom_geom_scatterpie_legend()
# ============================================================
# Description:
#   Create a custom legend for scatterpie plots, allowing
#   control over the pie sizes, spacing, and text labels.
#
#   The legend is composed of circular arcs representing
#   different radius values, horizontal guide lines, and
#   corresponding text labels.
#
# Arguments:
#   radius:
#     Numeric vector containing the pie radii to display
#     in the legend.
#
#   x:
#     Numeric coordinate specifying the horizontal position
#     of the legend.
#
#   y:
#     Numeric coordinate specifying the vertical position
#     of the legend.
#
#   n:
#     Maximum number of radius values to display.
#     If the input contains more than n values, evenly spaced
#     values across the radius range are selected.
#     Default is 5.
#
#   labeller:
#     Optional function used to convert radius values into
#     custom text labels.
#     If not provided, the original radius values are used.
#
#   textsize:
#     Numeric value controlling the size of the legend text.
#     Default is 6.
#
# Returns:
#   A list of ggplot2 layers containing:
#     - Circular arcs representing the pie radii.
#     - Horizontal guide lines indicating the radius values.
#     - Text labels describing each radius.
#
# Notes:
#   When the number of supplied radii exceeds n, values are
#   selected at evenly spaced intervals between the minimum
#   and maximum radius, using scatterpie:::round_digit().
#
#   If a custom labeller is supplied, it must be a function.
#   Otherwise, the function stops with an error.
#
#   The function uses geom_arc_bar() from ggforce and
#   internal functions from the scatterpie package.
#
#   Adapted from an example shared on the RStudio Community
#   forum:
#   https://community.rstudio.com/t/pie-chart-world-map-for-genetics/97192/2
# ============================================================
custom_geom_scatterpie_legend <- function(radius, x, y, n = 5, labeller, textsize = 6) {
  
  # -----------------------------
  # 1. Select radius values for the legend
  # -----------------------------
  # If more radius values are supplied than the requested
  # number of legend items, select evenly spaced values
  # across the range of the input radii.
  # round_digit() is used to simplify the selected values,
  # and unique() removes any duplicated values.
  if (length(radius) > n) {
    radius <- unique(sapply(
      seq(min(radius), max(radius), length.out = n),
      scatterpie:::round_digit
    ))
  }

  # -----------------------------
  # 2. Check whether a custom labeller is provided
  # -----------------------------
  # By default, use the original radius values as labels.
  # If a custom labeller function is supplied, check that
  # it is a valid function before activating custom labeling.  
  label <- FALSE  # default: no custom label function
  
  if (!missing(labeller)) {
    if (!inherits(labeller, "function")) {
      stop("labeller should be a function for converting radius")
    }
    label <- TRUE
  }
  
  # -----------------------------
  # 3. Prepare legend data
  # -----------------------------
  # Create a data frame containing the radius values,
  # arc angles, and coordinates required to draw the legend.
  #
  # Each arc spans a full circle (0 to 2*pi).
  # The vertical position is adjusted according to the
  # radius so that the circles are aligned along their bases.
  # maxr stores the largest radius for positioning the
  # guide lines and text labels.
  dd <- data.frame(
    r = radius,
    start = 0,
    end = 2 * pi,
    x = x,
    y = y + radius - max(radius),
    maxr = max(radius)
  )
  
  # -----------------------------
  # 4. Generate legend labels
  # -----------------------------
  # Apply the custom labeller function to the radius values
  # when one has been supplied.
  # Otherwise, use the original radius values as labels.
  dd$label <- if (label) labeller(dd$r) else dd$r
  
  # -----------------------------
  # 5. Create and return ggplot2 legend layers
  # -----------------------------
  # Return three ggplot2 layers:
  #   1. geom_arc_bar(): draws the circular shapes representing
  #      the different pie radii.
  #   2. geom_segment(): adds horizontal guide lines aligned
  #      with the top of each circle.
  #   3. geom_text(): displays the corresponding radius labels.
  #
  # inherit.aes = FALSE ensures that each layer uses only
  # the aesthetics defined within its own mapping.
  list(
    ggforce:::geom_arc_bar(
      aes_(x0 = ~x, y0 = ~y, r0 = ~r, r = ~r, start = ~start, end = ~end),
      data = dd,
      inherit.aes = FALSE
    ),
    geom_segment(
      aes_(x = ~x, xend = ~x + maxr * 1.5, y = ~y + r, yend = ~y + r),
      data = dd,
      inherit.aes = FALSE
    ),
    geom_text(
      aes_(x = ~x + maxr * 1.6, y = ~y + r, label = ~label),
      data = dd,
      hjust = "left",
      inherit.aes = FALSE,
      size = textsize
    )
  )
}


# ============================================================
# FUNCTION: plot_location_pies()
# ============================================================
# Description:
#   Generate a geographic map displaying the distribution
#   of species across sampling locations using pie charts.
#
#   Each pie chart represents the relative number of samples
#   belonging to each species at a given location. Pie sizes
#   are scaled according to the total number of samples.
#
#   Species are represented using predefined colours, with
#   optional species logos and names displayed in the legend.
#   Geographic locations are labelled directly on the map.
#
# Arguments:
#   data_table:
#     Data frame containing one row per sampling location.
#     Must include:
#       - Locations: name of the sampling location.
#       - coord_N.x: latitude coordinates.
#       - coord_W.x: longitude coordinates.
#       - radius: pie chart radius.
#     Additional columns must contain the sample counts
#     for each species.
#
#   species_info:
#     Data frame containing species metadata.
#     Must include:
#       - spec: species code.
#       - Color: colour assigned to each species.
#       - link: path or URL to the species logo.
#       - Species: full species name.
#
#   radius_factor:
#     Numeric scaling factor used to convert pie chart radii
#     into sample counts for the legend labels.
#     Default is 0.9.
#
#   map_limits:
#     Numeric vector defining the geographic extent of the map,
#     in the following order:
#       c(xmin, xmax, ymin, ymax).
#     Default limits cover the western Atlantic and Caribbean
#     sampling region.
#
#   show_legend:
#     Logical value indicating whether the species legend
#     should be displayed.
#     If FALSE, the legend is hidden.
#     Default is FALSE.
#
# Returns:
#   A ggplot object containing:
#     - A world map restricted to the specified geographic area.
#     - Pie charts showing species composition at each location.
#     - Sampling location labels.
#     - Geographic annotations.
#     - An optional species legend.
#
# Notes:
#   The function uses the radius column already present in
#   data_table to determine pie chart sizes.
#
#   The species count columns are identified automatically
#   by excluding the location, coordinate, radius and total
#   columns.
#
#   The custom pie-size legend is generated using
#   custom_geom_scatterpie_legend(). Its labels are converted
#   back into approximate sample counts using:
#     10^(radius / radius_factor).
#
#   The position of selected location labels is adjusted
#   manually to improve readability and avoid overlap.
#
#   The commented-out code for calculating radius is retained
#   in the original function but is not currently executed.
#
#   Required packages and functions include ggplot2, maps,
#   scatterpie, ggtext and custom_geom_scatterpie_legend().
# ============================================================
plot_location_pies <- function(data_table, species_info, radius_factor = 0.9,
                               map_limits = c(-100.15, -55.12, 6.00, 31.97),
                               show_legend = FALSE) {
  
  # -----------------------------
  # 1. Load world map data
  # -----------------------------
  # Retrieve the world map coordinates used to draw the
  # geographic background.
  world <- map_data('world')

  # -----------------------------
  # 2. Prepare species colours and legend labels
  # -----------------------------
  # Copy the species metadata and create a named colour vector,
  # associating each species code with its assigned colour.
  info_table <- species_info
  color_map <- setNames(info_table$Color, info_table$spec)

  # Create HTML-formatted legend labels containing the species
  # logo and scientific name. These labels are rendered using
  # element_markdown() in the plot theme.
  label_map <- setNames(
      paste0("<img src='", info_table$link, "' width='120' /><br>*H. ", info_table$Species, "*"),
      info_table$spec
  )
  
  # -----------------------------
  # 3. Identify species count columns
  # -----------------------------
  # Identify the columns containing sample counts for each species.
  # Geographic information and summary variables are excluded
  # so that only species count columns are used in the pie charts.
  species_cols <- colnames(data_table)[!(colnames(data_table) %in% c("Locations", "coord_N.x", "coord_W.x", "radius", "total"))]
  
  # The following block can be used to calculate pie radii
  # directly from species counts if the radius column is absent.
  # It is currently commented out and therefore not executed.
  #
  # if(!"radius" %in% colnames(data_table)) {
  #   data_table <- data_table %>%
  #     mutate(radius = log10(rowSums(across(all_of(species_cols)))) * radius_factor)
  # }
  
  # -----------------------------
  # 4. Draw the base map and species pie charts
  # -----------------------------
  # Initialize the plot using the world map data.
  # Sampling locations are represented by pie charts, with
  # each pie segment corresponding to a species.
  p <- ggplot(data = world, aes(long, lat)) +
    geom_map(map = world, aes(map_id = region), fill = "grey", color = "#F6F6F6", alpha = 0.8) +
    
    # Add pie charts at the geographic coordinates of each
    # sampling location. Pie segment sizes are proportional
    # to the species sample counts, while the overall pie
    # radius is determined by the radius column.
    geom_scatterpie(aes(x = coord_W.x, y = coord_N.x, group = Locations, r = radius),
                    data = data_table, cols = species_cols, color = NA, alpha = 1) +
    
    # -----------------------------
    # i. Add custom pie-size legend
    # -----------------------------
    # Display a custom legend showing the relationship between
    # pie chart radius and the corresponding sample count.
    # The labeller converts radius values back into approximate
    # sample counts using the inverse of the logarithmic scaling.
    custom_geom_scatterpie_legend(data_table$radius, x = -64, y = 26, n = 4,
                                   labeller = function(x) round(10^(x / radius_factor), digits = 0)) +
    

    # -----------------------------
    # ii. Add sampling location labels
    # -----------------------------
    # Label each pie chart with its corresponding sampling
    # location. Horizontal and vertical positions are adjusted
    # for selected locations to improve label readability.
    geom_text(aes(x = coord_W.x, y = coord_N.x, label = Locations,
                  hjust = ifelse(.data$Locations %in% c("Quintana Roo", "Alacranes Reef", "San Andrés", "Guna Yala"), NA, 1.2),
                  vjust = ifelse(.data$Locations %in% c("Cayo Arenas"), NA, -2)),
              data = data_table, color = "grey20", size = 6, fontface = "italic", position = position_dodge(width = 1)) +
    
    # -----------------------------
    # iii. Add geographic annotations
    # -----------------------------
    # Add labels identifying major geographic features
    # to provide context for the sampling locations.
    annotate(geom = "text", x = -90, y = 26, label = "Gulf of Mexico", fontface = "italic", color = "grey", size = 4) +
    annotate(geom = "text", x = -77, y = 15, label = "Caribbean Sea", fontface = "italic", color = "grey", size = 4) +
    annotate(geom = "text", x = -73, y = 30, label = "Atlantic", fontface = "italic", color = "grey", size = 4) +
    
    # Indicate the meaning of the custom pie-size legend.    
    annotate(geom = "text", x = -64, y = 30, label = "Sample size", fontface = "bold", color = "black", size = 6) +

    # Map limits
    coord_sf(xlim = map_limits[1:2], ylim = map_limits[3:4], expand = FALSE) +
    
    # Species colors + logos
    scale_fill_manual(values = color_map,
                      labels = label_map) +
    
    # Theme
    theme_minimal() +
    theme(
      legend.title = element_blank(),
      legend.text = element_markdown(size = 8),
      legend.position = if(show_legend) "bottom" else "none",
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank()
    )
  
  return(p)
}


# ============================================================
# FUNCTION: plot_species_geo_overview()
# ============================================================
# Description:
#   Create a species-by-location overview plot showing sample
#   counts using sized circles, species logos and names.
#   Locations are grouped by geographic region and species
#   are ordered according to their frequency.
#
# Arguments:
#   dat:
#     Sample-level data frame containing species codes (spec)
#     and geographic location codes (geo).
#
#   species_info:
#     Species metadata containing species codes (spec),
#     full names (Species), colours (Color) and logo paths (link).
#
#   geo_table:
#     Geographic metadata containing location codes (geo)
#     and corresponding location names (Locations).
#
# Returns:
#   A ggplot object showing species sample counts across
#   geographic locations, including regional annotations.
#
# Notes:
#   Sample counts are calculated for each species and location.
#   Additional totals are generated by species and location.
#   Geographic codes are standardized before plotting:
#   "flo" is replaced by "flk" and "por" by "pri".
# ============================================================
plot_species_geo_overview <- function(dat, species_info, geo_table) {
  
  # -----------------------------
  # 1. Prepare species colours and labels
  # -----------------------------
  # Associate each species code with its colour and
  # HTML-formatted logo/name label.
  color_map <- setNames(species_info$Color, species_info$spec)
  label_map <- setNames(
    paste0("<img src='", species_info$link, "' width='30' /><br>*H. ", species_info$Species, "*"),
    species_info$spec
  )

  # -----------------------------
  # 2. Define species and geographic groups
  # -----------------------------
  # Classify species into ingroup/outgroup categories
  # and locations into their corresponding geographic regions.
  ingroup <- c("abe", "aff", "atl", "cas", "chl", "eco", "esp", "flo", "gem", "gum", 
              "gut", "ind", "lib", "may", "nig", "pro", "pue", "ran", "tan", "uni")
  outgroup <- c("Total")

  gulf <- c("liz", "tam", "ala", "arc", "are", "flk", "ver")
  west_carib <- c("bel", "boc", "gun", "hon", "san", "qui")
  east_carib <- c("bar", "hai", "pri", "uvi", "tob")
  
  # -----------------------------
  # 3. Calculate sample counts
  # -----------------------------
  # Count samples for each species and location.
  # Standardize geographic codes before summarizing totals.
  counts <- dat %>%
    dplyr::count(spec, geo) %>%
    replace(is.na(.), 0) %>%
    arrange(spec) %>%
    mutate(geo = ifelse(geo == "flo", "flk", geo),
           geo = ifelse(geo == "por", "pri", geo))
  
  # -----------------------------
  # 4. Add species and location totals
  # -----------------------------
  # Calculate row totals within each species group.
  # Reformat the generated total rows and fill species labels.
  test1 <- counts %>%
    split(.$spec) %>%
    purrr::map_df(~ janitor::adorn_totals(., where = "row")) %>%
    mutate(geo = ifelse(spec == "Total", "Total", geo),
           spec = ifelse(spec == "Total", NA, spec)) %>%
    fill(spec, .direction = "down")

  # Calculate row totals within each geographic location.
  # Fill location codes for the generated total rows.  
  test2 <- counts %>%
    split(.$geo) %>%
    purrr::map_df(~ janitor::adorn_totals(., where = "row")) %>%
    mutate(geo = ifelse(geo == "-", NA, geo)) %>%
    fill(geo, .direction = "down")

  # Combine both sets of totals and remove duplicated rows.
  t <- unique(rbind(test1, test2))

  # Calculate the overall sample count for plot annotation.
  sum <- textGrob(sum(counts$n), gp = gpar(col="black", fontsize = 22, fontface = "bold"))

  # -----------------------------
  # 5. Order species
  # -----------------------------
  # Group species into ingroup and outgroup categories,
  # then order them by decreasing sample count.
  order_sp <- t %>%
    mutate(group_sp = case_when(
      spec %in% ingroup ~ "ingroup",
      spec %in% outgroup ~ "outgroup"
    )) %>%
    dplyr::count(spec, group_sp) %>%
    group_by(group_sp) %>%
    arrange(desc(n), .by_group = TRUE) %>%
    pull(spec)

  # -----------------------------
  # 6. Order locations and identify regional boundaries
  # -----------------------------
  # Assign each location to its geographic region.  
  order_loc1 <- t %>%
    mutate(Region = case_when(
      geo %in% gulf ~ "Gulf of Mexico",
      geo %in% west_carib ~ "Western Caribbean",
      geo %in% east_carib ~ "Eastern Caribbean",
      geo %in% "Total" ~ " "
    ))

  # Order locations by region and sample count.    
  order_loc <- order_loc1 %>%
    dplyr::count(geo, Region) %>%
    group_by(Region) %>%
    arrange(match(Region, c("Western Caribbean", "Eastern Caribbean", "Gulf of Mexico", " ")),
            desc(n)) %>%
    pull(geo)

  # Calculate the last position of each region for
  # drawing vertical separators between geographic groups.
  region_boundaries <- order_loc1 %>%
    filter(Region != " ") %>%
    distinct(geo, Region) %>%
    mutate(geo_num = as.numeric(factor(geo, levels = order_loc))) %>%
    group_by(Region) %>%
    summarise(max_x = max(geo_num)) %>%
    ungroup() %>%
    pull(max_x)

  # Calculate the midpoint of each region for its label.
  region_labels <- order_loc1 %>%
    filter(Region != " ") %>%
    distinct(geo, Region) %>%
    mutate(geo_num = as.numeric(factor(geo, levels = order_loc))) %>%
    group_by(Region) %>%
    summarise(mid_x = mean(geo_num)) %>%
    ungroup()

  # -----------------------------
  # 7. Prepare geographic labels
  # -----------------------------
  # Retain locations present in the summary and order them
  # according to their position in the plot.
  geo_table_filtered <- geo_table %>%
    filter(geo %in% t$geo) %>%
    arrange(match(geo, order_loc))

  # Create a named vector linking geographic codes
  # to their full location names.
  x_labels <- setNames(geo_table_filtered$Locations, geo_table_filtered$geo)
  

  # -----------------------------
  # 8. Build species-by-location count plot
  # -----------------------------
  # Apply the calculated species and location orders.
  # Circle size represents sample count, while colour
  # identifies the corresponding species.
  p <- t %>%
    mutate(
      geo = fct_relevel(geo, order_loc),
      spec = fct_relevel(spec, rev(order_sp))
    ) %>%
    ggplot(aes(x = geo, y = spec)) +
    geom_count(aes(size = n, color = spec), show.legend = FALSE) +
    geom_text(aes(label = n), size = 6, nudge_x = 0.4, color = "gray50") +
    # Add separators between geographic regions and
    # distinguish the total row from the species rows.    
    geom_vline(xintercept = region_boundaries + 0.6, # remove last
             col = "gray80", linetype = "dashed") +
    geom_hline(yintercept = 1.5, col = "gray80", linetype = "dashed") +
    # Apply species colours and scale circle sizes.    
    scale_color_manual(values = color_map) +
    scale_size_area(max_size = 20) +
    # Replace geographic codes with full location names,
    # alternating label positions to improve readability.    
    scale_x_discrete(
      labels = function(geo) {
        ifelse(
          is.na(x_labels[geo]),
          "Total",
          ifelse(
            seq_along(x_labels[geo]) %% 2 == 0,
            paste0("\n", x_labels[geo]),
            paste0(x_labels[geo], "\n")
          )
        )
      }
    ) +
    coord_cartesian(clip = "off") +
    labs(title = NULL, x = NULL, y = NULL) +
    # Add geographic region names above the corresponding
    # groups and display the overall sample count.
    geom_text(
      data = region_labels,
      aes(x = mid_x, y = length(unique(t$spec)) + 0.8, label = Region),
      color = "gray20",
      size = 7
    ) +
    annotation_custom(sum, xmin = max(region_boundaries) + 1, xmax = max(region_boundaries) + 1, ymin = 1, ymax = 1) +
    # Apply the final plot theme.
    theme_minimal() +
    theme(
      panel.grid.major = element_blank(),
      axis.text.x = element_text(face = "bold", size = 15),
      axis.text.y = element_blank(),
      plot.margin = margin(t = 0.5, r = 0.5, b = 0.25, l = 1.5, unit = "cm")
    )

  # -----------------------------
  # 9. Add species logos and names
  # -----------------------------
  # Retain metadata for species present in the summary,
  # then display their logos and scientific names beside
  # the corresponding rows.
  species_info_subset <- species_info %>%
  filter(spec %in% unique(t$spec))

  p <- p +
  geom_image(
    data = species_info_subset,
    aes(x = -0.95, y = spec, image = link),
    inherit.aes = FALSE,
    size = 0.08, by = "width"
  ) +
  geom_text(
    data = species_info_subset,
    aes(x = -0.85, y = spec, label = paste0("H. ", Species)),
    hjust = 0, vjust = 2, size = 5, fontface = "italic"
  )

  return(p)                                    
}


# ============================================================
# FUNCTION: get_nh_result_paths()
# ============================================================
# Description:
#   Identify result directories generated by NewHybrids
#   within the specified base directory.
#
# Arguments:
#   base_dir:
#     Root directory containing NewHybrids result folders.
#
# Returns:
#   Character vector of paths to directories matching
#   the NH.Results/..._Results structure.
# ============================================================
get_nh_result_paths <- function(base_dir) {
  
  # -----------------------------
  # 1. Identify NewHybrids result directories
  # -----------------------------
  # Recursively list directories and retain those matching
  # the expected NH.Results/..._Results structure.
  list.dirs(base_dir, recursive = TRUE, full.names = TRUE) %>%
    keep(~ grepl("NH.Results/.+_Results$", .x))
}

# ============================================================
# FUNCTION: read_pofz()
# ============================================================
# Description:
#   Read NewHybrids PofZ results and associate individual
#   ancestry probabilities with population-pair and location
#   information extracted from the directory structure.
#
# Arguments:
#   path:
#     Path to the NewHybrids result directory containing
#     PofZ.txt and individuals.txt files.
#
# Returns:
#   A long-format data frame containing individual ancestry
#   probabilities, hybrid class, population pair, run and
#   geographic location. Returns NULL if either input file
#   is missing.
#
# Notes:
#   Population codes and location codes are extracted
#   from the directory names.
# ============================================================
read_pofz <- function(path) {

  # -----------------------------
  # 1. Locate input files
  # -----------------------------
  # Identify the PofZ results and corresponding individual
  # names file.
  pofz_file <- list.files(path, pattern = "PofZ.txt", full.names = TRUE)
  print(pofz_file)
  indiv_file <- list.files(path, pattern = "individuals.txt", full.names = TRUE)
  print(indiv_file)

  # Return NULL if either required file is missing.
  if (length(pofz_file) == 0 | length(indiv_file) == 0) {
    return(NULL)
  }

  # -----------------------------
  # 2. Extract run and location information
  # -----------------------------
  # Retrieve the population-pair directory and run name.
  pair_dir <- dirname(dirname(dirname(path)))
  print(pair_dir)

  runname <- basename(pair_dir)
  print(runname) 

  # Extract the geographic location code from the directory path.
  loc <- basename(dirname(dirname(dirname(dirname(path)))))
  print(loc)

  # Split the run name into its two population codes.
  pops <- str_split(runname, "_")[[1]]
  print(pops)

  # -----------------------------
  # 3. Read ancestry probabilities and individual names
  # -----------------------------
  # Read the PofZ table, assigning column names to the
  # individual identifiers and ancestry probability classes.
  df <- vroom::vroom(pofz_file,
                     delim = "\t",
                     skip = 1,
                     col_names = c("indNR", "IndivName",
                                   "P1", "P2", "F1", "F2",
                                   "P1_bc", "P2_bc"))

  # Replace individual names with those from individuals.txt.
  inds <- readLines(indiv_file)
  df$IndivName <- inds

  # -----------------------------
  # 4. Reshape and annotate results
  # -----------------------------
  # Convert ancestry probability columns into long format
  # and add the corresponding run, populations and location.
  df <- df %>%
    pivot_longer(cols = -c(indNR, IndivName),
                 names_to = "class",
                 values_to = "prob") %>%
    mutate(
      run = runname,
      pop1 = pops[1],
      pop2 = pops[2],
      loc = loc
    )
  print(df)

  return(df)

}

# ============================================================
# FUNCTION: get_hybrid_colors()
# ============================================================
# Description:
#   Generate the colour palette used to represent NewHybrids
#   ancestry classes in plots.
#
# Arguments:
#   None.
#
# Returns:
#   Named colour vector assigning colours to the six
#   ancestry classes: P1, P1_bc, F1, F2, P2_bc and P2.
#
# Notes:
#   The palette is based on the Red-Green-Gold diverging
#   palette from ggthemes, with additional lightened colours.
# ============================================================
get_hybrid_colors <- function() {

  # -----------------------------
  # 1. Generate and arrange colours
  # -----------------------------
  # Combine the original diverging palette with lightened
  # versions, then assign colours to ancestry classes.
  clr <- paletteer_c("ggthemes::Red-Green-Gold Diverging", 3) %>%
    c(., clr_lighten(.)) %>%
    color()

  clr[c(1,4,2,5,6,3)] %>%
    set_names(c("P1","P1_bc","F1","F2","P2_bc","P2"))
}


# ============================================================
# FUNCTION: plot_location()
# ============================================================
# Description:
#   Plot NewHybrids ancestry probabilities for individuals
#   sampled at a single geographic location.
#
#   Individuals are displayed as stacked bars representing
#   their ancestry probabilities across the six hybrid classes.
#   Species identity is indicated by a coloured strip, while
#   hybrid individuals are highlighted in bold.
#
# Arguments:
#   df:
#     Long-format data frame containing individual ancestry
#     probabilities and metadata. Expected columns include
#     IndivName, class, prob, pop1, pop2 and loc.
#
#   species_meta:
#     Species metadata containing species codes (spec),
#     full names (Species), colours (Color) and logo paths (link).
#
# Returns:
#   A ggplot object showing individual ancestry proportions,
#   grouped by population pair and annotated with location,
#   species and ancestry information.
#
# Notes:
#   Individuals with F1 or F2 probabilities above 0.99
#   are identified as hybrids and highlighted in bold.
#
#   Species codes are extracted from individual names.
#   Location titles are assigned using the predefined
#   geographic code-to-name mapping.
#
#   Requires get_hybrid_colors() and ggnewscale.
# ============================================================
plot_location <- function(df, species_meta) {

  # -----------------------------
  # 1. Identify hybrid individuals
  # -----------------------------
  # Identify individuals with F1 or F2 ancestry probabilities
  # above 0.99.
  hybrids <- df %>%
    filter(class %in% c("F1", "F2"), prob > 0.99) %>%
    pull(IndivName) %>%
    unique()

  # -----------------------------
  # 2. Extract species codes and order individuals
  # -----------------------------
  # Extract species codes from individual names and arrange
  # individuals by species and sample identifier.
  df <- df %>%
      mutate(
        spec = stringr::str_extract(IndivName, "[a-z]{3}"),
      ) %>%
      arrange(spec, IndivName)
  
  df$ind_label <- factor(df$IndivName, levels = unique(df$IndivName))
  print(df)

  # -----------------------------
  # 3. Prepare species labels and colours
  # -----------------------------
  # Create named vectors for species colours, names and
  # logo-based labels.
  color_map <- setNames(species_meta$Color, species_meta$spec)
  species_labels <- setNames(paste0("*H. ", species_meta$Species, "*"), species_meta$spec)

  # Include species logos in the population-pair facet labels.
  label_map <- setNames(
    paste0(
      "<img src='", species_meta$link, "' width='60'/><br>*H. ",
      species_meta$Species, "*"
    ),
    species_meta$spec
  )

  # Create a label identifying the two populations compared
  # in each NewHybrids run.
  df <- df %>%
    mutate(
      run_label = paste0(
        label_map[pop1],
        " - ",
        label_map[pop2]
      )
    )

  # -----------------------------
  # 4. Define ancestry colours and factor order
  # -----------------------------
  # Retrieve the ancestry palette and arrange hybrid classes
  # in the desired plotting order.
  colors <- get_hybrid_colors()

  df$class <- factor(df$class,
                   levels = c("P1", "P1_bc", "F1", "F2", "P2_bc", "P2"))

  # Assign full names to geographic location codes.
  loc_names <- c(
    bel = "Belize",
    boc = "Panama",
    hon = "Honduras",
    pri = "Puerto Rico",
    flk = "Florida Keys"
  )

  loc_title <- loc_names[unique(df$loc)[1]]

  # -----------------------------
  # 5. Prepare species annotation data
  # -----------------------------
  # Create a separate table linking each individual
  # to its species for the coloured annotation strip.
  strip_df <- df %>%
    distinct(ind_label, spec)

  # -----------------------------
  # 6. Build ancestry proportion plot
  # -----------------------------
  # Display ancestry probabilities as stacked bars,
  # with a separate species-coloured strip below each bar.
  ggplot(df, aes(x = ind_label, y = prob, fill = class)) +
    geom_bar(stat = "identity", position = "stack") +
    scale_fill_manual(
      values = colors,
      breaks = c("P1", "P1_bc", "F1", "F2", "P2_bc", "P2"),
      name = "Ancestry",
      drop = FALSE
    ) +
    # Reset the fill scale to assign independent colours
    # to the species annotation strip.
    new_scale_fill() +
    geom_tile(
      data = strip_df,
      aes(x = ind_label, y = -0.05, fill = spec),
      height = 0.05,
      inherit.aes = FALSE
    ) +
    
    scale_fill_manual(values = color_map, labels = species_labels, name = "Species", drop = FALSE) +

    # Highlight individuals identified as hybrids.
    scale_x_discrete(
      labels = function(x) {
        ifelse(
          x %in% hybrids,
          paste0("<b>", x, "</b>"),
          x
        )
      }
    ) +
    # Keep ancestry proportions on a fixed 0–1 scale,
    # allowing space below zero for the species strip.
    scale_y_continuous(
      breaks = c(0, 1),
      limits = c(-0.1, 1),
      expand = c(0, 0)
    ) +
    # Create separate panels for each population pair.    
    facet_grid(run_label ~ .) +
    labs(
      x = NULL,
      y = NULL,
      title = loc_title
    ) +
    theme(
      legend.position = "left",
      strip.text.y = ggtext::element_markdown(angle = 0, size = 16),
      legend.text = element_markdown(size = 22),
      legend.title = element_text(size = 27),
      axis.text.x = ggtext::element_markdown(angle = 90, size = 18),
      axis.text.y = ggtext::element_markdown(angle = 90, size = 18),
      axis.title.x = element_blank(),
      axis.title.y = element_text(vjust = 4, size = 27),
      plot.title = element_text(size = 40, face = "bold"),
      line = element_blank(),
      rect = element_blank(),
      plot.background  = element_rect(fill = "white", colour = NA),
      panel.background = element_rect(fill = "white", colour = NA),
      panel.border = element_blank(),
      panel.grid.major = element_line(colour = "grey90", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      legend.background = element_blank(),
      legend.key = element_blank(),
      strip.background = element_blank()
    )
}


# ============================================================
# FUNCTION: plot_speciation_hypercube()
# ============================================================
# Description:
#   Create an interactive three-dimensional plot showing the
#   relationship between genetic divergence, phenotypic
#   divergence, and reproductive isolation.
#
#   Comparisons across all locations and comparisons within
#   locations are displayed as separate groups.
#
# Arguments:
#   - data           : Data frame containing pairwise species
#                      comparisons and their divergence values.
#                      Expected columns include:
#                      'species1', 'species2', 'level',
#                      'Location', 'distance_geno',
#                      'distance_pheno', and 'distance_asso'.
#   - label_location : Logical. If TRUE, location names are
#                      included in labels for within-location
#                      comparisons. Default: TRUE.
#
# Returns:
#   An interactive Plotly 3D plot with:
#   - X-axis: Genetic divergence (Fst).
#   - Y-axis: Phenotypic divergence.
#   - Z-axis: Reproductive isolation.
#   - Separate markers for between-species and within-location
#     comparisons.
#
# Notes:
#   - Comparisons with level = "all" are displayed as circles.
#   - Comparisons with level = "location" are displayed as
#     diamonds.
#   - Hover labels show the species pair, location (if enabled),
#     and the three divergence values.
#   - All three axes are fixed to the range 0–1.
#   - Requires: dplyr, plotly
# ============================================================
plot_speciation_hypercube <- function(
    data,
    label_location = TRUE) {

  # -----------------------------
  # 1. Create species-pair labels
  # -----------------------------
  data <- data %>%
    dplyr::mutate(
      species_pair = paste(
        species1,
        species2,
        sep = " – "
      )
    )

  # Add location names to labels when requested
  if (label_location) {
    data <- data %>%
      dplyr::mutate(
        label = ifelse(
          level == "location",

          paste0(
            "<i>H. ",
            species1,
            "</i> – <i>H. ",
            species2,
            "</i> ",
            "<b>(",
            Location,
            ")</b>"
          ),

          paste0(
            "<i>H. ",
            species1,
            "</i> – <i>H. ",
            species2,
            "</i>"
          )
        )
      )

  } else {
    data <- data %>%
      dplyr::mutate(
        label = paste0(
          "<i>H. ",
          species1,
          "</i> – <i>H. ",
          species2,
          "</i>"
        )
      )
  }

  # -----------------------------
  # 2. Separate between-species and within-location comparisons
  # -----------------------------
  data_all <- data %>%
    dplyr::filter(level == "all")

  data_location <- data %>%
    dplyr::filter(level == "location")

  # -----------------------------
  # 3. Initialise interactive 3D plot
  # -----------------------------
  p <- plotly::plot_ly()

  # Add comparisons across all locations
  if (nrow(data_all) > 0) {

    p <- p %>%
      plotly::add_markers(
        data = data_all,

        x = ~distance_geno,
        y = ~distance_pheno,
        z = ~distance_asso,

        name = "Between species",

        text = ~label,

        hovertemplate =
          paste0(
            "%{text}<br>",
            "Genetic: %{x:.3f}<br>",
            "Phenotypic: %{y:.3f}<br>",
            "RI: %{z:.3f}",
            "<extra></extra>"
          ),

        marker = list(
          size = 5,
          color = "#D09F64"
        )
      )
  }

  # Add comparisons within locations
  if (nrow(data_location) > 0) {

    p <- p %>%
      plotly::add_markers(
        data = data_location,

        x = ~distance_geno,
        y = ~distance_pheno,
        z = ~distance_asso,

        name = "Between sympatric species",

        text = ~label,

        hovertemplate =
          paste0(
            "%{text}<br>",
            "Genetic: %{x:.3f}<br>",
            "Phenotypic: %{y:.3f}<br>",
            "RI: %{z:.3f}",
            "<extra></extra>"
          ),

        marker = list(
          size = 5,
          symbol = "diamond",
          color = "#D06495"
        )
      )
  }

  # -----------------------------
  # 4. Configure axes, aspect ratio, and legend
  # -----------------------------
  p <- p %>%
    plotly::layout(
      scene = list(

        xaxis = list(
          title = "Genetic divergence (Fst)",
          range = c(
            0,
            1
            #max(data$distance_geno, na.rm = TRUE) * 1.05
          )
        ),

        yaxis = list(
          title = "Phenotypic divergence",
          range = c(
            0,
            1
            #max(data$distance_pheno, na.rm = TRUE) * 1.05
          )
        ),

        zaxis = list(
          title = "Reproductive isolation",
          range = c(0, 1)
        ),

        aspectmode = "cube"
      ),

      legend = list(
        title = list(
          text = "Comparison"
        ),
        size = 6
      )
    )

  return(p)
}


# ============================================================
# FUNCTION: fst_analysis()
# ============================================================
# Description:
#   Calculate pairwise Weir & Cockerham FST values between
#   populations using genotype data from a PLINK .gtraw file.
#
#   Populations are defined according to species or geographic
#   location, depending on the selected grouping mode.
#   Populations containing fewer than three individuals
#   are excluded before calculating pairwise FST.
#
#   The resulting pairwise FST values are displayed as a
#   heatmap, with each cell representing the genetic
#   differentiation between two populations.
#
# Arguments:
#   gtfile:
#     Path to the PLINK .gtraw genotype file.
#     Genotype data are expected to start at column 7,
#     following the sample and SNP information columns.
#
#   color_by:
#     Defines how populations are grouped:
#     "species" compares species within a geographic location,
#     while "location" compares geographic locations
#     within a species.
#
#   species_col:
#     Data frame containing species metadata.
#     Must include the columns "spec" and "Species".
#     Used to retrieve species names for plot annotations
#     when comparing geographic locations.
#
#   geo_map:
#     Data frame containing geographic location information.
#     Must include the columns "geo" and "Locations".
#     Used to retrieve location names for plot annotations
#     when comparing species.
#
#   label:
#     Character string identifying the analysis.
#     Used as the name under which the FST matrix is stored
#     in the global FST_RESULTS list.
#
# Returns:
#   An annotated ggplot object displaying the pairwise
#   FST matrix as a heatmap.
#
# Notes:
#   Sample names are cleaned before extracting species
#   and geographic codes.
#
#   Samples containing "PL17" are treated separately
#   when cleaning sample names: the first two underscore-
#   separated fields are retained. For all other samples,
#   everything after the first underscore is removed.
#
#   Species and geographic codes are extracted from
#   the cleaned sample names:
#     - Characters -5 to -3: species code.
#     - Last three characters: geographic code.
#
#   Populations containing fewer than three individuals
#   are excluded from the analysis.
#
#   At least two populations with three or more individuals
#   are required to calculate pairwise FST.
#
#   The calculated FST matrix is stored in the global
#   FST_RESULTS list using the supplied label.
#
#   Diagonal values (comparisons of populations with
#   themselves) are excluded from the heatmap.
#
#   Plot titles and panel labels are assigned according
#   to the selected grouping mode and the corresponding
#   species or geographic metadata.
#
#   The function requires pairwise_fst() and the global
#   FST_RESULTS list to be available.
# ============================================================
# fst_analysis <- function(gtfile, color_by, species_col, geo_map, label) {
  
#   # -----------------------------
#   # 1. Load genotype data
#   # -----------------------------
#   # Read the PLINK .gtraw file and extract genotype
#   # information, starting at column 7.
#   # Transpose the genotype table so that rows represent
#   # samples and columns represent SNPs.
#   gtraw <- read.table(gtfile, header = TRUE, check.names = FALSE)
#   geno <- t(gtraw[, 7:ncol(gtraw)])   # genotypes start at column 7
#   samples <- colnames(gtraw)[7:ncol(gtraw)]

#   # -----------------------------
#   # 2. Clean sample names and extract population codes
#   # -----------------------------
#   # Standardize sample names before extracting species
#   # and geographic codes.
#   # Samples containing "PL17" retain their first two
#   # underscore-separated fields, while all other samples
#   # retain only the text before the first underscore.
#   samples_clean <- ifelse(
#     grepl("PL17", samples),
#     sapply(strsplit(samples, "_"), function(x) paste(x[1:2], collapse = "_")),
#     sub("_.*", "", samples)
#   )
  
#   # Extract species and geographic codes from cleaned sample names.
#   spec <- substr(samples_clean, nchar(samples_clean) - 5, nchar(samples_clean) - 3)
#   geo <- substr(samples_clean, nchar(samples_clean) - 2, nchar(samples_clean))

#   # Assign populations according to the selected grouping mode.
#   pop <- if (color_by == "species") spec else geo

#   # -----------------------------
#   # 3. Filter populations by sample size
#   # -----------------------------
#   # Count the number of individuals in each population
#   # and retain only populations containing at least three samples.
#   pop_counts <- table(pop)
#   keep_pops <- names(pop_counts[pop_counts >= 3])

#   # Check that at least two populations remain for
#   # pairwise FST calculation.
#   if (length(keep_pops) < 2) {
#     message("Not enough populations with ≥3 individuals to compute pairwise FST.")
#     return(NULL)
#   }

#   # Retain only samples belonging to populations that
#   # passed the minimum sample-size threshold.
#   keep_idx <- pop %in% keep_pops
#   pop <- pop[keep_idx]
#   geno <- geno[keep_idx, , drop = FALSE]
#   samples_clean <- samples_clean[keep_idx]

#   # Assign cleaned sample names as genotype matrix row names.
#   rownames(geno) <- samples_clean

#   # -----------------------------
#   # 4. Define sample groups and calculate pairwise FST
#   # -----------------------------
#   # Create a tibble linking each sample to its corresponding
#   # population for pairwise FST calculation.
#   sample_groups <- tibble(
#     sample = samples_clean,
#     group  = pop
#   )

#   # Calculate pairwise Weir & Cockerham FST values
#   # between all retained populations.
#   fst_mat <- pairwise_fst(geno, sample_groups)

#   # Store the resulting FST matrix in the global results list
#   # using the supplied analysis label.
#   FST_RESULTS[[label]] <<- fst_mat$Fst

#   # -----------------------------
#   # 5. Prepare FST matrix for plotting
#   # -----------------------------
#   # Convert the pairwise FST results into a data.table.
#   fst_dt <- as.data.table(fst_mat$Fst)

#   # Remove diagonal comparisons (populations compared
#   # against themselves) from the heatmap.
#   fst_dt[pop1 == pop2, Fst := NA]

#   # -----------------------------
#   # 6. Build FST heatmap
#   # -----------------------------
#   # Display pairwise FST values as coloured tiles.
#   # Colour intensity represents the degree of genetic
#   # differentiation between populations.
#   p <- ggplot() +
#     geom_tile(data = fst_dt, aes(x = pop1, y = pop2, fill = Fst), color = "transparent") +
#     scale_fill_gradient(low = "#F3D6F3", high = "#A964B7", na.value = "transparent", name = "FST") +
    
#     # Display FST values inside each tile, rounded to
#     # three decimal places.    
#     geom_text(data = fst_dt,
#               aes(x = pop1, y = pop2, label = round(Fst, 3)),
#               size = 3, color = "black", fontface="bold") +
#     labs(x = "", y = "", fill = "FST") +  
#     scale_x_discrete(position = "top") +
#     labs(x = "", y = "") +
#     theme_minimal() +
#     theme(
#       legend.direction = "vertical",
#       legend.box = "horizontal",
#       legend.text = element_text(size = 10),
#       legend.title = element_text(size = 20),
#       legend.key.height = unit(1, "cm"),
#       panel.grid.major = element_blank(),
#       panel.grid.minor = element_blank(),
#       axis.text.x = element_text(angle = 0, size = 12),
#       axis.text.y = element_text(size = 12),
#       axis.ticks = element_blank(),
#       aspect.ratio = 1
#     ) +
#     guides(color = guide_legend(ncol = 1))

#   # -----------------------------
#   # 7. Determine plot title
#   # -----------------------------
#   # Retrieve the species or geographic code represented
#   # by the retained samples and match it to the corresponding
#   # metadata table to generate the plot title.
#   if(color_by == "species"){

#     # Identify the geographic location represented by the samples.
#     geo_val <- unique(geo)
    
#     title_val <- if(length(geo_val) == 1) geo_map$Locations[geo_map$geo == geo_val] else ""
    
#     # Assign panel labels to the corresponding locations.    
#     if (title_val=="Panama") {
#         title_val <- "(b) Panama"
#       } else if (title_val=="Cayos Arcas") {
#         title_val <- "(e) Cayos Arcas"
#       } else if (title_val=="Belize") {
#         title_val <- "(a) Belize"
#       } else if (title_val=="Florida Keys") {
#         title_val <- "(g) Florida Keys"
#       } else if (title_val=="Barbados") {
#         title_val <- "(f) Barbados"
#       } else if (title_val=="Guna Yala") {
#         title_val <- "(h) Guna Yala"
#       } else if (title_val=="Honduras") { 
#         title_val <- "(c) Honduras"
#       } else if (title_val=="Puerto Rico") { 
#         title_val <- "(d) Puerto Rico"
#       } else if (title_val=="Quintana Roo") {
#         title_val <- "(i) Quintana Roo"
#       } else {
#         title_val <- ""
#       }
#   } else if(color_by == "location"){

#     # Identify the species represented by the samples
#     # and retrieve its full name from the species metadata.
#     species_val <- unique(spec)
    
#     title_val <- if (length(species_val) == 1) paste0("H. ", species_col$Species[species_col$spec == species_val]) else ""

#     # Assign panel labels to the corresponding species.    
#     if (title_val=="H. puella") {
#         title_val <- "(a) H. puella"
#       } else if (title_val=="H. nigricans") {
#         title_val <- "(b) H. nigricans"
#       } else if (title_val=="H. unicolor") {
#         title_val <- "(c) H. unicolor"
#       } else if (title_val=="H. chlorurus") {
#         title_val <- "(f) H. chlorurus"
#       } else if (title_val=="H. aberrans") {
#         title_val <- "(d) H. aberrans"
#       } else if (title_val=="H. indigo") {
#         title_val <- "(i) H. indigo"
#       } else if (title_val=="H. affinis") {
#         title_val <- "(e) H. affinis"
#       } else if (title_val=="H. gemma") {
#         title_val <- "(g) H. gemma"
#       } else if (title_val=="H. gummigutta") {
#         title_val <- "(h) H. gummigutta"
#       } else if (title_val=="H. sp1") {
#         title_val <- "(j) H. sp1"
#       } else {
#         title_val <- ""
#       }
#   }
#   print(title_val)


#   # -----------------------------
#   # 8. Annotate and return plot
#   # -----------------------------
#   # Add the corresponding location or species title above
#   # the heatmap. Location titles are displayed in bold,
#   # while species titles are displayed in bold italics.
#   if (color_by == "species") {
#     p_annot <- annotate_figure(
#       p,
#       top = text_grob(title_val, color = "black", face = "bold", size = 20, x = unit(0, "lines"), vjust=0, hjust=0)#, fig.lab.pos = "top.left"
#     )
#   } else if (color_by == "location") {
#       p_annot <- annotate_figure(
#       p,
#       top = text_grob(title_val, color = "black", face = "bold.italic", size = 20, x = unit(0, "lines"), vjust=0, hjust=0)#, fig.lab.pos = "top.left"
#     )
#   }

#   return(p_annot)
# }


# # ============================================================
# # genome wide dxy plots
# # ============================================================
# plot_genome_dxy <- function(dxy, chromosome_info) {

#   print(dxy)
#   print(chromosome_info)

#   ggplot(
#     dxy,
#     aes(
#       x = genome_pos,
#       y = dxy
#     )
#   ) +

#     geom_point(
#       size = 0.3,
#       alpha = 0.5
#     ) +

#     geom_vline(
#       data = chromosome_info,
#       aes(xintercept = offset),
#       linewidth = 0.3,
#       colour = "grey70"
#     ) +

#     scale_x_continuous(
#       breaks = chromosome_info$centre,
#       labels = levels(chromosome_info$chromosome),
#       expand = expansion(mult = c(0.01, 0.01))
#     ) +

#     theme_classic() +

#     labs(
#       x = "Linkage group",
#       y = "dXY"
#     )
# }


# ============================================================
# FUNCTION: plot_distance_correlation()
# ============================================================
# Description:
#   Generate a scatterplot showing the relationship between
#   two distance or correlation variables, with a fitted
#   linear regression line.
#
#   Optional Pearson and Spearman correlation statistics
#   can be displayed directly on the plot.
#
# Arguments:
#   df:
#     Data frame containing the variables to plot.
#
#   x_col:
#     Name of the column used for the x-axis.
#
#   y_col:
#     Name of the column used for the y-axis.
#
#   x_lab:
#     Label displayed on the x-axis.
#
#   y_lab:
#     Label displayed on the y-axis.
#
#   title:
#     Optional plot title (default: NULL).
#
#   pearson_res:
#     Optional Pearson correlation or Mantel test result
#     containing the correlation coefficient and p-value.
#
#   spearman_res:
#     Optional Spearman correlation or Mantel test result.
#
#   plot_color:
#     Colour used for points and the regression line
#     (default: "black").
#
# Returns:
#   A ggplot object showing the relationship between the
#   two variables, with a fitted linear regression line
#   and optional Pearson correlation statistics.
#
# Notes:
#   Correlation results can be supplied either as cor.test()
#   objects or Mantel test results.
#
#   When both correlation results are provided, Pearson
#   statistics are extracted and displayed on the plot.
#
#   Spearman statistics are extracted but are not currently
#   displayed.
#
#   Requires ggplot2.
# ============================================================
# plot_distance_correlation <- function(
#   df,
#   x_col,
#   y_col,
#   x_lab,
#   y_lab,
#   title = NULL,
#   pearson_res = NULL,
#   spearman_res = NULL,
#   plot_color = "black") {

#   # -----------------------------
#   # 1. Build scatterplot and regression line
#   # -----------------------------
#   # Display the relationship between the selected variables
#   # and add a fitted linear regression with confidence interval.
#   p <- ggplot(
#       df,
#       aes(
#         x = .data[[x_col]],
#         y = .data[[y_col]]
#       )
#     ) +
#     geom_point(size = 3, alpha = 0.8, color = plot_color) +
#     geom_smooth(
#       method = "lm",
#       se = TRUE,
#       linewidth = 1,
#       color = plot_color,
#       fill = plot_color
#     ) +
#     labs(
#       x = x_lab,
#         y = y_lab,
#         title = title
#     ) +
#     theme_classic()

#   # -----------------------------
#   # 2. Extract and display correlation statistics
#   # -----------------------------
#   # Add Pearson statistics when both Pearson and Spearman
#   # results are supplied.
#   if (!is.null(pearson_res) & !is.null(spearman_res)) {

#     # ---------------------------
#     # Pearson correlation
#     # ---------------------------
#     # Extract the correlation coefficient and p-value
#     # depending on whether the result comes from a Mantel
#     # test or cor.test().
#     if ("signif" %in% names(pearson_res)) {
#       pearson_r <- pearson_res$statistic
#       pearson_p <- pearson_res$signif

#     } else {
#       pearson_r <- pearson_res$estimate
#       pearson_p <- pearson_res$p.value
#     }

#     # ---------------------------
#     # Spearman correlation
#     # ---------------------------
#     # Extract Spearman statistics using the same approach.
#     if ("signif" %in% names(spearman_res)) {
#       spearman_r <- spearman_res$statistic
#       spearman_p <- spearman_res$signif
#     } else {
#       spearman_r <- spearman_res$estimate
#       spearman_p <- spearman_res$p.value
#     }

#     # Display Pearson correlation coefficient and p-value.
#     p <- p +
#       annotate(
#         "text",
#         x = Inf,
#         y = Inf,
#         hjust = 1.1,
#         vjust = 1.5,
#         size = 5,
#         label = paste0(
#           "Pearson r = ",
#           round(pearson_r, 3),
#           "\nP = ",
#           signif(pearson_p, 3)
#           # "\n\nSpearman r = ",
#           # round(spearman_r, 3),
#           # "\nP = ",
#           # signif(spearman_p, 3)
#         )
#       )
#   }

#   return(p)
# }