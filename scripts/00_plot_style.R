# Shared publication style for manuscript figures.
# Palette supplied by the project owner on 2026-11-12.

palette_11 <- c(
  light_cyan = '#D9F0FA',
  lavender = '#EDE7F6',
  pale_bluegray = '#C7D6E6',
  blue = '#8FB7E3',
  pink_light = '#FFD1E1',
  gray_dark = '#BDBDBD',
  gray = '#D0D0D0',
  gray_light = '#E5E5E5',
  pink = '#F8BBD0',
  slate = '#90A4AE',
  sky = '#B3E5FC'
)

condition_colors <- c(
  Nonlesion = palette_11[['blue']], Lesion = palette_11[['pink']],
  nonlesion = palette_11[['blue']], lesion = palette_11[['pink']]
)
patient_colors <- c(P1 = palette_11[['slate']], P2 = palette_11[['blue']], P3 = palette_11[['sky']])

kc_state_colors <- c(
  KC_suprabasal = palette_11[['slate']],
  KC_basal_quiescent = palette_11[['pale_bluegray']],
  KC_terminal_differentiation = palette_11[['lavender']],
  KC_basal_activated = palette_11[['sky']],
  KC_hyperproliferative_inflammatory = palette_11[['pink']],
  KC_hyperproliferative_lesional = palette_11[['pink_light']],
  KC_proliferating = palette_11[['blue']],
  KC_hair_follicle = palette_11[['light_cyan']]
)

major_colors <- c(
  Keratinocyte = palette_11[['pink_light']],
  Fibroblast = palette_11[['pale_bluegray']],
  Endothelial = palette_11[['sky']],
  Myeloid = palette_11[['blue']],
  T_NK = palette_11[['lavender']],
  Melanocyte = palette_11[['pink']],
  Pericyte_SMC = palette_11[['slate']],
  Sweat_gland = palette_11[['light_cyan']],
  Langerhans = palette_11[['gray']],
  cDC = palette_11[['gray_dark']],
  Myeloid_DC_mixed = '#AEB8C2',
  Lymphatic_endothelial = '#C9D6DD'
)

theme_nature <- function(base_size = 7, legend_position = 'right') {
  theme_classic(base_size = base_size, base_family = 'Arial') +
    theme(
      text = element_text(colour = '#202020'),
      axis.line = element_line(linewidth = 0.35, colour = '#454545'),
      axis.ticks = element_line(linewidth = 0.3, colour = '#454545'),
      axis.text = element_text(size = 6, colour = '#303030'),
      axis.title = element_text(size = 7, colour = '#202020'),
      plot.title = element_text(size = 8, face = 'bold', hjust = 0, margin = margin(b = 3)),
      plot.subtitle = element_text(size = 6.2, colour = '#505050', margin = margin(b = 2)),
      legend.title = element_text(size = 6),
      legend.text = element_text(size = 5.7),
      legend.key = element_blank(),
      legend.background = element_blank(),
      legend.position = legend_position,
      panel.grid = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(size = 6.5, face = 'bold'),
      plot.margin = margin(4, 4, 4, 4)
    )
}

save_pub <- function(plot, stem, width, height, dpi = 300) {
  ggsave(
    filename = paste0(stem, '.pdf'),
    plot = plot,
    width = width,
    height = height,
    device = cairo_pdf
  )
  png(
    filename = paste0(stem, '.png'),
    width = round(width * dpi),
    height = round(height * dpi),
    res = dpi,
    type = 'cairo'
  )
  print(plot)
  dev.off()
}
