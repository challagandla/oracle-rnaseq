# Multi-species OrgDb / KEGG dispatch.
# Returns a list with $orgdb (loaded), $kegg_org, $species_name.
get_species_config <- function(species_yaml_path, species_key) {
  cfg <- yaml::read_yaml(species_yaml_path)
  if (!species_key %in% names(cfg)) {
    stop("Species '", species_key, "' not in species.yaml. Known: ",
         paste(names(cfg), collapse = ", "))
  }
  s <- cfg[[species_key]]
  if (!requireNamespace(s$orgdb, quietly = TRUE)) {
    stop("OrgDb '", s$orgdb, "' is not installed. Install via BiocManager::install('", s$orgdb, "').")
  }
  library(s$orgdb, character.only = TRUE)
  list(
    orgdb_name = s$orgdb,
    orgdb      = get(s$orgdb),
    kegg_org   = s$kegg_org,
    species    = species_key,
    assembly   = s$assembly
  )
}
