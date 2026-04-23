# Inciso 2
tamano <- function(DNA){
  tam = length(DNA)
}

# Inciso 3
porcentaje_bases <- function(secuencia) {
  letras <- c("A", "T", "C", "G")
  total <- length(secuencia)
  
  resultados <- numeric(4)
  for (letra in letras){
    conteo <- sum(secuencia == letra)
    porcentaje <- (conteo / total) * 100
    resultados[letra] <- porcentaje
    cat(letra, ":", porcentaje, "%\n")
  }
  return(resultados)
}
  

############## Main #############

library("Biostrings")
library(ggplot2)
library(ggthemes)
library(ggrepel)
library(dslabs)
library(gridExtra)

files <- c(
  "data/MN908947.3.fasta",
  "data/MT163719.1.fasta",
  "data/OZ068383.1.fasta",
  "data/OZ184300.1.fasta",
  "data/OZ455360.1.fasta",
  "data/PZ233447.1.fasta",
  "data/PZ239284.1.fasta",
  "data/PZ239293.1.fasta",
  "data/PZ297450.1.fasta",
  "data/PZ111331.1.fasta"
)

# function to compute base percentages
get_base_df <- function(file_path) {
  dna <- readDNAStringSet(file_path)
  
  per <- alphabetFrequency(dna, baseOnly = TRUE, as.prob = TRUE) * 100
  inv <- reverse(dna)
  
  data.frame(
    A = per[1, "A"],
    C = per[1, "C"],
    G = per[1, "G"],
    T = per[1, "T"],
    dataset = tools::file_path_sans_ext(basename(file_path)),
    dna = as.character(dna),
    inverse = as.character(inv)
  )
}

# apply to all files
df_list <- lapply(files, get_base_df)

# combine into one dataframe
df_all <- do.call(rbind, df_list)

ds_theme_set()

library(ggplot2)
# Inciso 2
ggplot(df_all, aes(x = dataset, y = (nchar(dna)), fill = dataset)) +
  geom_col(position = "dodge") +
  theme_minimal() +
  labs(
    x = "Variante del virus",
    y = "Longitud de secuencia",
    title = "Longitudes de secuencia de ADN"
  ) +
  coord_cartesian(ylim = c(29650, 29950)) +
  theme_economist() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5))

# Inciso 3
a_graph <- ggplot(df_all, aes(x = dataset, y = A, fill = dataset)) +
  geom_col(position = "dodge") +
  theme_minimal() +
  labs(
    x = "Variante del virus",
    y = "Porcentaje de Adenina (%)",
    title = "Composición de nucleótidos: Porcentaje de adenina por variante"
  ) +
  coord_cartesian(ylim = c(29.5, 30)) +
  theme_economist() + 
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5))

t_graph <- ggplot(df_all, aes(x = dataset, y = T, fill = dataset)) +
  geom_col(position = "dodge") +
  theme_minimal() +
  labs(
    x = "Variante del virus",
    y = "Porcentaje de Timina (%)",
    title = "Composición de nucleótidos: Porcentaje de Timina por variante"
  ) +
  coord_cartesian(ylim = c(31.9, 32.3)) +
  theme_economist() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5))

c_graph <- ggplot(df_all, aes(x = dataset, y = C, fill = dataset)) +
  geom_col(position = "dodge") +
  theme_minimal() +
  labs(
    x = "Variante del virus",
    y = "Porcentaje de Citosina (%)",
    title = "Composición de nucleótidos: Porcentaje de Citosina por variante"
  ) +
  coord_cartesian(ylim = c(18, 18.4)) +
  theme_economist() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5))

g_graph <- ggplot(df_all, aes(x = dataset, y = G, fill = dataset)) +
  geom_col(position = "dodge") +
  theme_minimal() +
  labs(
    x = "Variante del virus",
    y = "Porcentaje de Guanina (%)",
    title = "Composición de nucleótidos: Porcentaje de Guanina por variante"
  ) +
  coord_cartesian(ylim = c(19.3, 19.7)) +
  theme_economist() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5))

grid.arrange(a_graph, t_graph, c_graph, g_graph, ncol = 2)

# Inciso 4
ggplot(df_all, aes(x = dataset, y = (G + C), fill = dataset)) +
  geom_col(position = "dodge") +
  theme_minimal() +
  labs(
    x = "Variante del virus",
    y = "Porcentaje %GC (%)",
    title = "Composición de nucleótidos: Porcentaje %GC"
  ) +
  coord_cartesian(ylim = c(37, 38)) +
  theme_economist() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5))

# Inciso 5
n <- 10
dna_head <- substr(df_all$dna, 1, n)
dna_tail <- substr(df_all$dna, nchar(df_all$dna) - n + 1, nchar(df_all$dna))

inv_head <- substr(df_all$inverse, 1, n)
inv_tail <- substr(df_all$inverse, nchar(df_all$inverse) - n + 1, nchar(df_all$inverse))

# combine with "..."
dna_line <- paste0(dna_head, "...", dna_tail)
inv_line <- paste0(inv_head, "...", inv_tail)

# print each row as two lines
for (i in seq_along(dna_line)) {
  cat(df_all$dataset[i], "\n")
  cat(dna_line[i], "\n")
  cat(inv_line[i], "\n\n")
}