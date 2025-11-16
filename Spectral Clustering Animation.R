#################Spectral Clustering Animations ################################

library(tidyverse)
library(plotly)

# Generate spherical uniform distributions of data in 3D (concentric shells)
set.seed(1748)

# Set min and max radii for each shell
min_vals <- c(0.05, 0.5, 1.5)
max_vals <- c(0.15, 0.8, 2.0)
n_per <- 250  # Points per shell
x <- y <- z <- numeric(0)

# Generate distributions using parameters
for (i in 1:3) {
  u <- runif(n_per)
  r3_min <- min_vals[i]^3
  r3_max <- max_vals[i]^3
  r <- (r3_min + (r3_max - r3_min) * u)^{1/3}
  theta <- runif(n_per, 0, 2 * pi)
  phi <- acos(1 - 2 * runif(n_per))
  x_temp <- r * sin(phi) * cos(theta)
  y_temp <- r * sin(phi) * sin(theta)
  z_temp <- r * cos(phi)
  x <- c(x, x_temp)
  y <- c(y, y_temp)
  z <- c(z, z_temp)
}

# Create data frame
data <- data.frame(x = x, y = y, z = z)

# Kmeans Application
set.seed(1748)
# Run Kmeans algorithm with 3 clusters
km <- kmeans(data, 3)
# Retrieve and store cluster assignments
kmeans_clusters <- km$cluster
kmeans_results <- cbind(data, cluster = as.factor(kmeans_clusters))

# Spectral Clustering:
# Create Similarity matrix of Euclidean distance between points
S <- as.matrix(dist(data))
# Create Degree matrix (adjacency based on mutual kNN)
D <- matrix(0, nrow = nrow(data), ncol = nrow(data))  # empty nxn matrix
for (i in 1:nrow(data)) {
  # Find top 10 nearest neighbors using Euclidean distance
  index <- order(S[i, ])[2:11]
  # Assign value to neighbors
  D[i, ][index] <- 1
}
# Find mutual neighbors
D = D + t(D)
D[D == 2] = 1
# Find degrees of vertices
degrees = colSums(D)
n = nrow(D)
# Compute normalized Laplacian matrix
laplacian = diag(n) - diag(degrees^(-1/2)) %*% D %*% diag(degrees^(-1/2))
# Compute eigenvectors
eigenvectors = eigen(laplacian, symmetric = TRUE)
# Select the eigenvectors corresponding to the smallest non-trivial eigenvalues
# For 3 clusters, use 2 eigenvectors (k-1)
eigenvectors = eigenvectors$vectors[, (n - 2):(n - 1)]
set.seed(1748)
# Run Kmeans on eigenvectors
sc = kmeans(eigenvectors, 3)
# Pull clustering results
sc_results = cbind(data, cluster = as.factor(sc$cluster))



################################ANIMATIONS######################################


# Prepare animated 3D plots where points appear gradually
# Define colors
cluster_colors <- c("violetred2", "darkorchid2", "darkolivegreen2")
# Number of frames for animation (points added in batches) - reduced for testing visibility
num_frames <- 20 # Reduced to make additions more noticeable per frame
batch_size <- ceiling(nrow(data) / num_frames)
# For K-means
kmeans_results_shuf <- kmeans_results[sample(nrow(kmeans_results)), ]
points_list_k <- list()
for (i in 1:num_frames) {
  show_up_to <- min(i * batch_size, nrow(data))
  temp <- kmeans_results_shuf[1:show_up_to, ]
  temp$frame <- i
  points_list_k[[i]] <- temp
}
points_df_k <- do.call(rbind, points_list_k)
p_k <- plot_ly(points_df_k, x = ~x, y = ~y, z = ~z,
               color = ~cluster, colors = cluster_colors,
               type = "scatter3d",
               mode = "markers",
               marker = list(size = 6, opacity = 1),
               
               frame = ~frame,
               hoverinfo = "text",
               text = ~paste("X:", sprintf("%.3f", x), "<br>Y:", sprintf("%.3f", y), "<br>Z:", sprintf("%.3f", z), "<br>Cluster:", cluster),
               showlegend = TRUE) %>%
  animation_opts(frame = 500, transition = 100, redraw = TRUE) %>% # Slower frame for visibility, redraw=TRUE for potential fix
  animation_slider(currentvalue = list(prefix = "Frame: ")) %>%
  animation_button(label = "Play") %>%
  layout(title = list(text = "Animated 3D K-Means Clustering", font = list(color = "white")),
         paper_bgcolor = "black",
         font = list(color = "white"),
         scene = list(bgcolor = "black",
                      xaxis = list(title = list(text = "X", font = list(color = "white")),
                                   tickfont = list(color = "white"),
                                   gridcolor = "gray",
                                   zerolinecolor = "gray",
                                   backgroundcolor = "black",
                                   spikecolor = "red"),
                      yaxis = list(title = list(text = "Y", font = list(color = "white")),
                                   tickfont = list(color = "white"),
                                   gridcolor = "gray",
                                   zerolinecolor = "gray",
                                   backgroundcolor = "black",
                                   spikecolor = "red"),
                      zaxis = list(title = list(text = "Z", font = list(color = "white")),
                                   tickfont = list(color = "white"),
                                   gridcolor = "gray",
                                   zerolinecolor = "gray",
                                   backgroundcolor = "black",
                                   spikecolor = "red"),
                      aspectmode = "cube"),
         legend = list(bgcolor = "black", bordercolor = "gray", font = list(color = "white")))
# For Spectral Clustering
sc_results_shuf <- sc_results[sample(nrow(sc_results)), ]
points_list_sc <- list()
for (i in 1:num_frames) {
  show_up_to <- min(i * batch_size, nrow(data))
  temp <- sc_results_shuf[1:show_up_to, ]
  temp$frame <- i
  points_list_sc[[i]] <- temp
}
points_df_sc <- do.call(rbind, points_list_sc)
p_sc <- plot_ly(points_df_sc, x = ~x, y = ~y, z = ~z,
                color = ~cluster,
                colors = cluster_colors,
                type = "scatter3d",
                mode = "markers",
                marker = list(size = 3, opacity = 0.7),
                frame = ~frame,
                hoverinfo = "text",
                text = ~paste("X:", sprintf("%.3f", x), "<br>Y:", sprintf("%.3f", y), "<br>Z:", sprintf("%.3f", z), "<br>Cluster:", cluster),
                showlegend = TRUE) %>%
  animation_opts(frame = 500, transition = 100, redraw = TRUE) %>%
  animation_slider(currentvalue = list(prefix = "Frame: ")) %>%
  animation_button(label = "Play") %>%
  layout(title = list(text = "Animated 3D Spectral Clustering", font = list(color = "white")),
         paper_bgcolor = "black",
         font = list(color = "white"),
         scene = list(bgcolor = "black",
                      xaxis = list(title = list(text = "X", font = list(color = "white")),
                                   tickfont = list(color = "white"),
                                   gridcolor = "gray",
                                   zerolinecolor = "gray",
                                   backgroundcolor = "black",
                                   spikecolor = "red"),
                      yaxis = list(title = list(text = "Y", font = list(color = "white")),
                                   tickfont = list(color = "white"),
                                   gridcolor = "gray",
                                   zerolinecolor = "gray",
                                   backgroundcolor = "black",
                                   spikecolor = "red"),
                      zaxis = list(title = list(text = "Z", font = list(color = "white")),
                                   tickfont = list(color = "white"),
                                   gridcolor = "gray",
                                   zerolinecolor = "gray",
                                   backgroundcolor = "black",
                                   spikecolor = "red"),
                      aspectmode = "cube"),
         legend = list(bgcolor = "black", bordercolor = "gray", font = list(color = "white")))
# Display the animations (interactive in RStudio viewer or browser)
p_k
p_sc

# To save as HTML for sharing (open in browser to see animation - click play if needed)
htmlwidgets::saveWidget(p_k, "kmeans_3d_animation.html")
htmlwidgets::saveWidget(p_sc, "spectral_3d_animation.html")

# Define the target directory (using forward slashes for R compatibility)
target_dir <- "C:/Users/danie/OneDrive - Northeastern University/Spectral Clustering Guide"

target_dir <-"https://drive.google.com//drive//folders//1j3b-jEUFEdVQ2ipghuirE4McMl595-cG"

# To save as HTML for sharing (open in browser to see animation - click play if needed)
htmlwidgets::saveWidget(p_k, file.path(target_dir, "kmeans_3d_animation.html"), selfcontained = TRUE)
htmlwidgets::saveWidget(p_sc, file.path(target_dir, "spectral_3d_animation.html"), selfcontained = TRUE)

# Automatically open the saved HTML files in your default browser (if running interactively)
if (interactive()) {
  browseURL(file.path(target_dir, "kmeans_3d_animation.html"))
  browseURL(file.path(target_dir, "spectral_3d_animation.html"))
}
