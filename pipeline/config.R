
Sys.setenv(R_CONFIG_ACTIVE = 'META')  # définir la section active

cfg <- config::get(file = "config.yml")   # lit la section active
# Exposer la config globalement
options(project.cfg   = cfg)

# Construire des chemins absolus
root   <- cfg$paths$project_root %||% here::here()

paths  <- list(
  output  = fs::path(root, cfg$paths$output),
  tmp     = fs::path(root, cfg$paths$tmp)
)
#options(project.paths = paths)

