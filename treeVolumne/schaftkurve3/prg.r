# ==============================================================================
# MODUL 1: BASIS-STRUKTUR, 1-PUNKT-MODELL & ANALYTISCHE AUSWERTUNG
# (Eigenständig lauffähig in Base-R ohne externe Pakete oder 2-Punkt-Erweiterung)
# ==============================================================================

.plogis_clamped <- function(x) {
  1.0 / (1.0 + exp(-pmin(pmax(x, -30.0), 30.0)))
}

terminal_diameter <- function(H, dt_max) {
  dt_0 <- min(0.1, 0.25 * dt_max)
  if (H >= 1.3) dt_max else dt_0 + (dt_max - dt_0) * (1.0 - ((1.3 - H) / 1.3)^2)
}

dbh_to_dr <- function(dbh, H, dt_max) {
  if (H < 1.3) {
    terminal_diameter(H, dt_max) + H
  } else {
    max(dbh, terminal_diameter(H, dt_max)) + 1.3
  }
}

dr_to_dbh <- function(dr, H) {
  if (H < 1.3) 0.0 else max(0.0, dr - 1.3)
}

#' Erstellt das C1-stetige Schaftprofil aus Gesamthöhe H [m] und Referenzdurchmesser dr [cm].
fit_taper_1pt <- function(H, dr, dt_max, hip, b_coef, c2_coef,
                          bark = NULL, max_c0_factor = 1.8) {
  if (H <= 0.0) stop("Baumhöhe H muss > 0 sein.")
  if (dr <= 0.0) stop("Referenzdurchmesser dr muss > 0 sein.")

  dt <- terminal_diameter(H, dt_max)
  hw <- min(max(hip[1] * (1.0 + H)^hip[2] - hip[1], 0.01 * H), 0.85 * H)

  H_eff  <- max(1.3, H)
  b_exp  <- min(max(.plogis_clamped(b_coef[1]  + b_coef[2]  / H_eff    + b_coef[3]  * log1p(dr)), 0.08), 0.92)
  c2_exp <- min(max(.plogis_clamped(c2_coef[1] + c2_coef[2] * log1p(H) + c2_coef[3] * log1p(dr)), 0.08), 0.92)
  limit_c0 <- max_c0_factor * dr

  if (H <= 1.3 + 1e-6) {
    c0    <- min(max(dt + 1e-4, dr), limit_c0)
    denom <- 1.0 + (b_exp * hw) / (c2_exp * (H - hw))
    a     <- (c0 - dt) / (denom * (H - hw)^b_exp)
    dw    <- a * (H - hw)^b_exp + dt
    sw    <- -a * b_exp * (H - hw)^(b_exp - 1.0)
    c1    <- sw / (c2_exp * hw^(c2_exp - 1.0))
    return(structure(list(
      H = H, dr = dr, hw = hw, c0 = c0, dw = dw, dt = dt,
      a = a, b = b_exp, c1 = c1, c2 = c2_exp, bark = bark
    ), class = "TaperProfile"))
  }

  h1     <- 1.3
  denom  <- 1.0 + (b_exp * hw) / (c2_exp * (H - hw))
  d1_min <- dt + (H / denom) * ((H - 1.3) / (H - hw))^b_exp
  d1     <- max(d1_min, dr - 1.3)

  if (h1 <= hw) {
    omega <- (b_exp * hw) / (c2_exp * (H - hw)) * (1.0 - (h1 / hw)^c2_exp)
    dw <- (d1 + dt * omega) / (1.0 + omega)
    a  <- (dw - dt) / (H - hw)^b_exp
    sw <- -a * b_exp * (H - hw)^(b_exp - 1.0)
    c1 <- sw / (c2_exp * hw^(c2_exp - 1.0))
    c0 <- dw - c1 * hw^c2_exp

    if (c0 > limit_c0) {
      c0 <- limit_c0
      f_c2 <- function(c2_t) {
        om  <- (b_exp * hw) / (c2_t * (H - hw)) * (1.0 - (h1 / hw)^c2_t)
        tdw <- (d1 + dt * om) / (1.0 + om)
        ta  <- (tdw - dt) / (H - hw)^b_exp
        tsw <- -ta * b_exp * (H - hw)^(b_exp - 1.0)
        tdw - (tsw / (c2_t * hw^(c2_t - 1.0))) * hw^c2_t - limit_c0
      }
      el <- f_c2(0.01); eh <- f_c2(1.0)
      if (sign(el) != sign(eh)) {
        c2_exp <- uniroot(f_c2, c(0.01, 1.0), tol = 1e-10)$root
        omega  <- (b_exp * hw) / (c2_exp * (H - hw)) * (1.0 - (h1 / hw)^c2_exp)
        dw <- (d1 + dt * omega) / (1.0 + omega)
        a  <- (dw - dt) / (H - hw)^b_exp
        sw <- -a * b_exp * (H - hw)^(b_exp - 1.0)
        c1 <- sw / (c2_exp * hw^(c2_exp - 1.0))
      } else {
        c2_exp <- 1.0
        c1 <- (d1 - c0) / h1
        dw <- c0 + c1 * hw
        a  <- (dw - dt) / (H - hw)^b_exp
      }
    }
  } else {
    a  <- (d1 - dt) / (H - h1)^b_exp
    dw <- a * (H - hw)^b_exp + dt
    sw <- -a * b_exp * (H - hw)^(b_exp - 1.0)
    c1 <- sw / (c2_exp * hw^(c2_exp - 1.0))
    c0 <- dw - c1 * hw^c2_exp

    if (c0 > limit_c0) {
      c0 <- limit_c0
      c2_exp <- min(max((sw * hw) / (dw - c0), 0.01), 1.0)
      c1 <- (dw - c0) / (hw^c2_exp)
    }
  }

  structure(list(
    H = H, dr = dr, hw = hw, c0 = c0, dw = dw, dt = dt,
    a = a, b = b_exp, c1 = c1, c2 = c2_exp, bark = bark
  ), class = "TaperProfile")
}

double_bark_thickness <- function(p, d_ob) {
  if (is.null(p$bark)) stop("Keine Rindenkoeffizienten (bark = c(alpha, beta, gamma)) übergeben.")
  max(0.0, p$bark[1] + p$bark[2] * d_ob + p$bark[3] * d_ob^2)
}

diameter_at_height <- function(p, h, under_bark = FALSE) {
  if (h < 0.0 || h > p$H) return(0.0)
  d_ob <- if (h <= p$hw) p$c0 + p$c1 * h^p$c2 else p$a * (p$H - h)^p$b + p$dt
  if (under_bark) max(0.0, d_ob - double_bark_thickness(p, d_ob)) else d_ob
}

height_at_diameter <- function(p, d_target, under_bark = FALSE) {
  d_ob <- d_target
  if (under_bark) {
    if (is.null(p$bark)) stop("Keine Rindenkoeffizienten übergeben.")
    alpha <- p$bark[1]; beta <- p$bark[2]; gamma <- p$bark[3]
    d_ob <- if (abs(gamma) < 1e-12) {
      (d_ob + alpha) / (1.0 - beta)
    } else {
      ((1.0 - beta) - sqrt(max(0.0, (1.0 - beta)^2 - 4.0 * gamma * (alpha + d_ob)))) / (2.0 * gamma)
    }
  }
  if (d_ob >= p$c0) return(0.0)
  if (d_ob <= p$dt) return(p$H)
  if (d_ob >= p$dw) {
    min(max(((d_ob - p$c0) / min(-1e-12, p$c1))^(1.0 / p$c2), 0.0), p$hw)
  } else {
    min(max(p$H - ((d_ob - p$dt) / max(1e-12, p$a))^(1.0 / p$b), p$hw), p$H)
  }
}

segment_volume <- function(p, h1, h2, under_bark = FALSE) {
  hs <- max(0.0, min(p$H, h1))
  he <- max(0.0, min(p$H, h2))
  if (hs >= he) return(0.0)

  if (hs < p$hw && he > p$hw) {
    return(segment_volume(p, hs, p$hw, under_bark) + segment_volume(p, p$hw, he, under_bark))
  }

  is_basal <- (he <= p$hw)
  if (!under_bark) {
    if (is_basal) {
      F_low <- function(h) {
        p$c0^2 * h + (2.0 * p$c0 * p$c1 * h^(p$c2 + 1.0)) / (p$c2 + 1.0) +
          (p$c1^2 * h^(2.0 * p$c2 + 1.0)) / (2.0 * p$c2 + 1.0)
      }
      return((pi / 40000.0) * (F_low(he) - F_low(hs)))
    } else {
      F_up <- function(h) {
        p$dt^2 * h - (2.0 * p$a * p$dt * (p$H - h)^(p$b + 1.0)) / (p$b + 1.0) -
          (p$a^2 * (p$H - h)^(2.0 * p$b + 1.0)) / (2.0 * p$b + 1.0)
      }
      return((pi / 40000.0) * (F_up(he) - F_up(hs)))
    }
  } else {
    if (is.null(p$bark)) stop("Keine Rindenkoeffizienten übergeben.")
    alpha <- p$bark[1]; beta <- p$bark[2]; gamma <- p$bark[3]
    A <- c(alpha^2, -2.0 * alpha * (1.0 - beta), (1.0 - beta)^2 + 2.0 * alpha * gamma,
           -2.0 * gamma * (1.0 - beta), gamma^2)
    if (is_basal) {
      se <- 0.0; ss <- 0.0
      for (n in 0:4) {
        for (k in 0:n) {
          bc <- choose(n, k) * p$c0^(n - k) * p$c1^k / (k * p$c2 + 1.0)
          se <- se + A[n + 1] * bc * he^(k * p$c2 + 1.0)
          ss <- ss + A[n + 1] * bc * hs^(k * p$c2 + 1.0)
        }
      }
      return((pi / 40000.0) * (se - ss))
    } else {
      z1 <- p$H - hs; z2 <- p$H - he
      sz1 <- 0.0; sz2 <- 0.0
      for (n in 0:4) {
        for (k in 0:n) {
          bc <- choose(n, k) * p$dt^(n - k) * p$a^k / (k * p$b + 1.0)
          sz1 <- sz1 + A[n + 1] * bc * z1^(k * p$b + 1.0)
          sz2 <- sz2 + A[n + 1] * bc * z2^(k * p$b + 1.0)
        }
      }
      return((pi / 40000.0) * (sz1 - sz2))
    }
  }
}

total_volume <- function(p, under_bark = FALSE) {
  segment_volume(p, 0.0, p$H, under_bark)
}

form_factor_hohenadl <- function(p) {
  total_volume(p) / ((pi / 40000.0) * diameter_at_height(p, 0.1 * p$H)^2 * p$H)
}

form_factor_basal <- function(p) {
  total_volume(p) / ((pi / 40000.0) * p$c0^2 * p$H)
}

# ==============================================================================
# MODUL 1B: KOEFFIZIENTEN FÜR DAS 1-PUNKT-MODELL & RINDENPARAMETER (13 ARTEN)
# ==============================================================================

COEF_1PT <- list(
  PiAb = list(name="Picea abies",           dt_max=0.80, hip=c(1.8104, 0.3590), b=c(-4.8380, 21.1273,  1.3035), c2=c(12.6104,  5.1364, -7.6961), bark=c(0.085149, 0.060934, -0.000228)),
  AbAl = list(name="Abies alba",            dt_max=0.80, hip=c(0.1500, 0.9468), b=c(-5.4767, 25.4514,  1.3096), c2=c( 0.1854, -0.6681, -0.9167), bark=c(0.085149, 0.060934, -0.000228)),
  PiSy = list(name="Pinus sylvestris",      dt_max=0.80, hip=c(3.5194, 0.1500), b=c(-0.0950,  2.8227,  0.2740), c2=c( 6.1584, -1.7073, -0.3100), bark=c(0.228020, 0.058820, -0.000180)),
  LaDe = list(name="Larix decidua",         dt_max=0.70, hip=c(4.3932, 0.1935), b=c(-2.1600, 11.1569,  0.7310), c2=c(10.6085,  3.4870, -6.0336), bark=c(0.326450, 0.088230, -0.000370)),
  PiSt = list(name="Pinus strobus",         dt_max=0.80, hip=c(0.6770, 0.5564), b=c(-1.1719,  6.3766,  0.3963), c2=c( 6.5055, -0.0057, -1.7366), bark=c(0.228020, 0.058820, -0.000180)),
  PsMe = list(name="Pseudotsuga menziesii", dt_max=0.80, hip=c(0.1500, 0.8762), b=c(-1.4691,  2.3351,  0.7372), c2=c( 2.8018,  0.4876, -1.2787), bark=c(0.085149, 0.060934, -0.000228)),
  PiCe = list(name="Pinus cembra",          dt_max=0.80, hip=c(0.1500, 0.8300), b=c( 0.7401,  0.6449,  0.0185), c2=c( 4.7587, -0.7011,  0.0024), bark=c(0.228020, 0.058820, -0.000180)),
  PiNi = list(name="Pinus nigra",           dt_max=0.80, hip=c(5.6077, 0.1500), b=c(-1.4346, -0.1071,  0.5868), c2=c(-5.2381,  0.1864,  0.4389), bark=c(0.244970, 0.097770, -0.000230)),
  ThPl = list(name="Thuja plicata",         dt_max=0.80, hip=c(0.1500, 0.8405), b=c(-2.9320, -0.0843,  1.1100), c2=c(-0.8011,  0.0819,  0.1359), bark=c(0.085149, 0.060934, -0.000228)),
  PiMu = list(name="Pinus mugo",            dt_max=0.80, hip=c(0.1500, 0.8355), b=c( 0.5130,  0.0932, -0.1485), c2=c(-0.7222,  0.0096,  0.0463), bark=c(0.228020, 0.058820, -0.000180)),
  AbGr = list(name="Abies grandis",         dt_max=0.80, hip=c(4.0211, 0.2114), b=c(-0.6126, -0.0170,  0.2247), c2=c(-1.0597,  0.0126,  0.0007), bark=c(0.085149, 0.060934, -0.000228)),
  ChSp = list(name="Chamaecyparis",         dt_max=0.80, hip=c(2.4303, 0.1500), b=c(-1.0407, -0.0085,  0.2924), c2=c(-1.7404,  0.0222,  0.0457), bark=c(0.085149, 0.060934, -0.000228)),
  FaSy = list(name="Fagus sylvatica",       dt_max=0.35, hip=c(5.2195, 0.1500), b=c(-1.9775, 16.0706,  0.5255), c2=c( 1.9633, -2.7408,  0.1885), bark=c(0.143690, 0.032120,  0.000010)),
  QuSp = list(name="Quercus spp.",          dt_max=0.50, hip=c(0.1500, 0.9036), b=c(-0.7010,  5.3098,  0.2638), c2=c(-1.0483,  0.6681,  0.7036), bark=c(0.443740, 0.068080, -0.000240)),
  JuRe = list(name="Juglans regia",         dt_max=0.45, hip=c(0.1714, 0.9500), b=c(-2.2069,  0.0744,  1.2072), c2=c(-4.7807,  0.2204,  1.1808), bark=c(0.371420, 0.056600,  0.000030)),
  PoTr = list(name="Populus tremula",       dt_max=0.35, hip=c(1.4383, 0.1693), b=c( 1.1180,  0.0189,  0.2944), c2=c(-0.3232, -0.5021,  0.4009), bark=c(0.143690, 0.032120,  0.000010)),
  FrSp = list(name="Fraxinus spp.",         dt_max=0.50, hip=c(5.6667, 0.1500), b=c(-0.2698,  0.1464,  0.2984), c2=c(-1.7679,  0.4031,  0.7977), bark=c(0.371420, 0.056600,  0.000030)),
  BePe = list(name="Betula pendula",        dt_max=0.35, hip=c(2.2448, 0.3787), b=c(-0.2252, -0.0259,  0.3829), c2=c(-0.8365, -0.0228, -0.0685), bark=c(0.160490, 0.054820, -0.000040)),
  AcSp = list(name="Acer spp.",             dt_max=0.40, hip=c(1.4383, 0.1693), b=c( 0.7953, -0.0007,  0.0951), c2=c(-2.1863,  0.0740,  0.1611), bark=c(0.165650, 0.044560,  0.000020)),
  CaSa = list(name="Castanea sativa",       dt_max=0.45, hip=c(4.1547, 0.1500), b=c( 0.1219, -0.0536,  0.4368), c2=c(-1.5633, -0.2537, -0.2093), bark=c(0.443740, 0.068080, -0.000240))
)
#' Komfort-Wrapper für das 1-Punkt-Modell anhand des Baumartencodes (z. B. "PiAb", "FaSy").
fit_taper_species_1pt <- function(species, H, dr, use_default_bark = TRUE,
bark = NULL, max_c0_factor = 1.8) {
if (!species %in% names(COEF_1PT)) stop(paste("Unbekannte Baumart:", species))
p <- COEF_1PT[[species]]
b_par <- if (!is.null(bark)) bark else if (use_default_bark) p$bark else NULL
fit_taper_1pt(H, dr, dt_max = p$dt_max, hip = p$hip, b_coef = p$b,
c2_coef = p$c2, bark = b_par, max_c0_factor = max_c0_factor)
}

# ==============================================================================
# MODUL 2A: ERWEITERUNG FÜR d0.3H (ALLE 13 ARTEN)
# (Benötigt Modul 1 & Modul 1B; unabhängig von Modul 2B)
# ==============================================================================

.c2_2pt <- function(x) 0.12 + 0.78 * .plogis_clamped(x)
.w2_weight <- function(kap0, kap1, h2, H) 0.20 + 0.80 * .plogis_clamped(kap0 + kap1 * (h2 / H - 0.30))

.fit_taper_2pt_given_c2 <- function(H, dr, d2_eff, h2, dt_max, hip, c2_exp,
                                    bark = NULL, max_c0_factor = 1.8) {
  dt <- terminal_diameter(H, dt_max)
  hw <- min(max(hip[1] * (1.0 + H)^hip[2] - hip[1], 0.01 * H), 0.85 * H)
  limit_c0 <- max_c0_factor * dr

  h1 <- 1.3
  d1 <- max(dt, dr - 1.3)

  if (h1 < hw && h2 >= hw) {
    err_b <- function(b_t) {
      a_t  <- (d2_eff - dt) / max(1e-6, H - h2)^b_t
      dw_t <- a_t * (H - hw)^b_t + dt
      sw_t <- -a_t * b_t * (H - hw)^(b_t - 1.0)
      c1_t <- sw_t / (c2_exp * hw^(c2_exp - 1.0))
      c0_t <- dw_t - c1_t * hw^c2_exp
      (c0_t + c1_t * h1^c2_exp) - d1
    }
    b_lo <- 1e-4; b_hi <- 4.0
    el <- err_b(b_lo); eh <- err_b(b_hi)
    b_opt <- if (sign(el) != sign(eh)) {
      uniroot(err_b, c(b_lo, b_hi), tol = 1e-10)$root
    } else if (abs(el) < abs(eh)) {
      b_lo
    } else {
      b_hi
    }
    a  <- (d2_eff - dt) / max(1e-6, H - h2)^b_opt
    dw <- a * (H - hw)^b_opt + dt
    sw <- -a * b_opt * (H - hw)^(b_opt - 1.0)
    c1 <- sw / (c2_exp * hw^(c2_exp - 1.0))
    c0 <- dw - c1 * hw^c2_exp
  } else if (h1 >= hw) {
    b_opt <- min(max(log(max(1e-6, d2_eff - dt) / max(1e-6, d1 - dt)) / log((H - h2) / (H - h1)), 0.05), 1.5)
    a  <- (d1 - dt) / max(1e-6, H - h1)^b_opt
    dw <- a * (H - hw)^b_opt + dt
    sw <- -a * b_opt * (H - hw)^(b_opt - 1.0)
    c1 <- sw / (c2_exp * hw^(c2_exp - 1.0))
    c0 <- dw - c1 * hw^c2_exp
  } else {
    c1 <- (d2_eff - d1) / (h2^c2_exp - h1^c2_exp)
    c0 <- d1 - c1 * h1^c2_exp
    dw <- c0 + c1 * hw^c2_exp
    sw <- c1 * c2_exp * hw^(c2_exp - 1.0)
    b_opt <- min(max((-sw * (H - hw)) / max(1e-6, dw - dt), 0.35), 1.5)
    a  <- (dw - dt) / max(1e-6, H - hw)^b_opt
  }

  if (c0 > limit_c0) {
    c0 <- limit_c0
    c1 <- (dw - c0) / (hw^c2_exp)
  }

  structure(list(
    H = H, dr = dr, hw = hw, c0 = c0, dw = dw, dt = dt,
    a = a, b = b_opt, c1 = c1, c2 = c2_exp, bark = bark
  ), class = "TaperProfile")
}

COEF_D03 <- list(
  PiAb = list(c2=c( 18.8517, -5.6111), kap0=-0.2548),
  AbAl = list(c2=c( 12.6259, -4.6295), kap0=-0.2992),
  PiSy = list(c2=c(  3.9704, -2.4333), kap0=-0.8997),
  LaDe = list(c2=c(  9.2381, -3.6541), kap0= 0.0711),
  PiSt = list(c2=c(  7.3866, -2.5175), kap0=-0.3184),
  PsMe = list(c2=c(  9.7252, -3.6067), kap0=-0.1214),
  PiCe = list(c2=c(  1.0102, -0.4322), kap0= 0.0643),
  PiNi = list(c2=c( -2.9645, -0.4382), kap0=-0.5109),
  ThPl = list(c2=c( -0.7357, -0.1032), kap0= 0.1088),
  PiMu = list(c2=c( -3.0557, -0.0170), kap0=-0.0112),
  AbGr = list(c2=c(  0.3966,  0.2506), kap0=-1.1496),
  ChSp = list(c2=c(  0.0140,  0.1183), kap0=-0.3429),
  FaSy = list(c2=c(-10.1491,  4.0470), kap0=-0.1288),
  QuSp = list(c2=c(  1.1831,  0.6208), kap0=-0.5574),
  JuRe = list(c2=c( -2.6994, -0.5691), kap0=-0.8898),
  PoTr = list(c2=c( -3.7702,  0.1038), kap0= 0.3626),
  FrSp = list(c2=c( -3.3431,  0.8518), kap0= 0.0185),
  BePe = list(c2=c( -1.6855,  0.1167), kap0= 0.4311),
  AcSp = list(c2=c( -2.9490, -0.0035), kap0=-0.0502),
  CaSa = list(c2=c( -2.5494, -0.4833), kap0= 0.1575)
)

fit_taper_d03 <- function(H, dr, d03, dt_max, hip, b_coef, c2_coef,
                          c2_d03_coef, kap0_d03, bark = NULL, max_c0_factor = 1.8) {
  if (H < 6.0) stop("Für d0.3H muss die Baumhöhe H >= 6.0 m betragen.")
  h2      <- 0.3 * H
  p1      <- fit_taper_1pt(H, dr, dt_max = dt_max, hip = hip, b_coef = b_coef, c2_coef = c2_coef)
  d03_1pt <- diameter_at_height(p1, h2)
  w2      <- .w2_weight(kap0_d03, 0.0, h2, H)
  d03_eff <- w2 * d03 + (1.0 - w2) * d03_1pt
  c2_exp  <- .c2_2pt(c2_d03_coef[1] + c2_d03_coef[2] * log1p(H))
  .fit_taper_2pt_given_c2(H, dr, d03_eff, h2, dt_max, hip, c2_exp, bark, max_c0_factor)
}

fit_taper_species_d03 <- function(species, H, dr, d03, use_default_bark = TRUE,
                                  bark = NULL, max_c0_factor = 1.8) {
  if (!(species %in% names(COEF_1PT) && species %in% names(COEF_D03))) {
    stop(paste("Unbekannte Baumart:", species))
  }
  p1 <- COEF_1PT[[species]]
  p2 <- COEF_D03[[species]]
  b_par <- if (!is.null(bark)) bark else if (use_default_bark) p1$bark else NULL
  fit_taper_d03(H, dr, d03, dt_max = p1$dt_max, hip = p1$hip, b_coef = p1$b, c2_coef = p1$c2,
                c2_d03_coef = p2$c2, kap0_d03 = p2$kap0, bark = b_par, max_c0_factor = max_c0_factor)
}

# ==============================================================================
# MODUL 2B: ERWEITERUNG FÜR d7 IN 7.0 m HÖHE (ALLE 13 ARTEN)
# (Benötigt Modul 1 & Modul 1B; eigenständig lauffähig auch ohne Modul 2A)
# ==============================================================================

if (!exists(".c2_2pt")) {
  .c2_2pt <- function(x) 0.12 + 0.78 * .plogis_clamped(x)
  .w2_weight <- function(kap0, kap1, h2, H) 0.20 + 0.80 * .plogis_clamped(kap0 + kap1 * (h2 / H - 0.30))
  .fit_taper_2pt_given_c2 <- function(H, dr, d2_eff, h2, dt_max, hip, c2_exp,
                                      bark = NULL, max_c0_factor = 1.8) {
    dt <- terminal_diameter(H, dt_max)
    hw <- min(max(hip[1] * (1.0 + H)^hip[2] - hip[1], 0.01 * H), 0.85 * H)
    limit_c0 <- max_c0_factor * dr
    h1 <- 1.3; d1 <- max(dt, dr - 1.3)
    if (h1 < hw && h2 >= hw) {
      err_b <- function(b_t) {
        a_t  <- (d2_eff - dt) / max(1e-6, H - h2)^b_t
        dw_t <- a_t * (H - hw)^b_t + dt
        sw_t <- -a_t * b_t * (H - hw)^(b_t - 1.0)
        c1_t <- sw_t / (c2_exp * hw^(c2_exp - 1.0))
        c0_t <- dw_t - c1_t * hw^c2_exp
        (c0_t + c1_t * h1^c2_exp) - d1
      }
      el <- err_b(1e-4); eh <- err_b(4.0)
      b_opt <- if (sign(el) != sign(eh)) uniroot(err_b, c(1e-4, 4.0), tol = 1e-10)$root else if (abs(el) < abs(eh)) 1e-4 else 4.0
      a  <- (d2_eff - dt) / max(1e-6, H - h2)^b_opt
      dw <- a * (H - hw)^b_opt + dt; sw <- -a * b_opt * (H - hw)^(b_opt - 1.0)
      c1 <- sw / (c2_exp * hw^(c2_exp - 1.0)); c0 <- dw - c1 * hw^c2_exp
    } else if (h1 >= hw) {
      b_opt <- min(max(log(max(1e-6, d2_eff - dt) / max(1e-6, d1 - dt)) / log((H - h2) / (H - h1)), 0.05), 1.5)
      a  <- (d1 - dt) / max(1e-6, H - h1)^b_opt
      dw <- a * (H - hw)^b_opt + dt; sw <- -a * b_opt * (H - hw)^(b_opt - 1.0)
      c1 <- sw / (c2_exp * hw^(c2_exp - 1.0)); c0 <- dw - c1 * hw^c2_exp
    } else {
      c1 <- (d2_eff - d1) / (h2^c2_exp - h1^c2_exp); c0 <- d1 - c1 * h1^c2_exp
      dw <- c0 + c1 * hw^c2_exp; sw <- c1 * c2_exp * hw^(c2_exp - 1.0)
      b_opt <- min(max((-sw * (H - hw)) / max(1e-6, dw - dt), 0.35), 1.5)
      a  <- (dw - dt) / max(1e-6, H - hw)^b_opt
    }
    if (c0 > limit_c0) { c0 <- limit_c0; c1 <- (dw - c0) / (hw^c2_exp) }
    structure(list(H = H, dr = dr, hw = hw, c0 = c0, dw = dw, dt = dt,
                   a = a, b = b_opt, c1 = c1, c2 = c2_exp, bark = bark), class = "TaperProfile")
  }
}

COEF_D7 <- list(
  PiAb = list(c2=c(21.2940, -6.5171), kap0=-0.6942, kap1= 8.3181),
  AbAl = list(c2=c(-4.9589, -0.9649), kap0=-0.9787, kap1=19.9231),
  PiSy = list(c2=c(14.1516, -5.2889), kap0=-1.4016, kap1=12.3776),
  LaDe = list(c2=c( 9.4292, -3.9034), kap0=-0.0622, kap1=16.8870),
  PiSt = list(c2=c( 5.4552, -2.2559), kap0=-0.5960, kap1=10.3638),
  PsMe = list(c2=c(-4.0086, -0.6153), kap0=-0.3754, kap1=15.3836),
  PiCe = list(c2=c( 2.4249, -0.1275), kap0= 0.2545, kap1= 2.8690),
  PiNi = list(c2=c(-3.4616, -0.2947), kap0=-0.1299, kap1= 1.2316),
  ThPl = list(c2=c( 0.9980, -0.1184), kap0= 0.5966, kap1=-0.5706),
  PiMu = list(c2=c( 1.1355, -0.1020), kap0= 0.9937, kap1= 0.0045),
  AbGr = list(c2=c(-0.1872,  0.4443), kap0=-0.8090, kap1= 0.1454),
  ChSp = list(c2=c( 1.2007, -0.0626), kap0= 0.1141, kap1= 1.3397),
  FaSy = list(c2=c( 4.2191, -1.7032), kap0=-0.4942, kap1= 4.7495),
  QuSp = list(c2=c( 6.0424, -1.9686), kap0=-0.6358, kap1= 4.5025),
  JuRe = list(c2=c(-2.9710, -0.2936), kap0= 1.2925, kap1=-3.0182),
  PoTr = list(c2=c(-2.3458, -0.1829), kap0=-0.1709, kap1= 0.8283),
  FrSp = list(c2=c(-2.5373,  0.4783), kap0=-0.1663, kap1= 1.4953),
  BePe = list(c2=c(-3.6469,  0.6731), kap0= 1.5498, kap1=-0.1484),
  AcSp = list(c2=c(-2.4682,  0.1626), kap0=-1.3329, kap1= 1.0964),
  CaSa = list(c2=c(-0.8354, -0.2197), kap0= 2.2722, kap1= 0.0288)
)

fit_taper_d7 <- function(H, dr, d7, dt_max, hip, b_coef, c2_coef,
                         c2_d7_coef, kap0_d7, kap1_d7, bark = NULL, max_c0_factor = 1.8) {
  if (H < 10.0) stop("Für d7 muss die Baumhöhe H >= 10.0 m betragen.")
  h2     <- 7.0
  p1     <- fit_taper_1pt(H, dr, dt_max = dt_max, hip = hip, b_coef = b_coef, c2_coef = c2_coef)
  d7_1pt <- diameter_at_height(p1, h2)
  w2     <- .w2_weight(kap0_d7, kap1_d7, h2, H)
  d7_eff <- w2 * d7 + (1.0 - w2) * d7_1pt
  c2_exp <- .c2_2pt(c2_d7_coef[1] + c2_d7_coef[2] * log1p(H))
  .fit_taper_2pt_given_c2(H, dr, d7_eff, h2, dt_max, hip, c2_exp, bark, max_c0_factor)
}

fit_taper_species_d7 <- function(species, H, dr, d7, use_default_bark = TRUE,
                                 bark = NULL, max_c0_factor = 1.8) {
  if (!(species %in% names(COEF_1PT) && species %in% names(COEF_D7))) {
    stop(paste("Unbekannte Baumart:", species))
  }
  p1 <- COEF_1PT[[species]]
  p2 <- COEF_D7[[species]]
  b_par <- if (!is.null(bark)) bark else if (use_default_bark) p1$bark else NULL
  fit_taper_d7(H, dr, d7, dt_max = p1$dt_max, hip = p1$hip, b_coef = p1$b, c2_coef = p1$c2,
               c2_d7_coef = p2$c2, kap0_d7 = p2$kap0, kap1_d7 = p2$kap1, bark = b_par, max_c0_factor = max_c0_factor)
}

# ==============================================================================
# MODUL 3: EINFACHES ANWENDUNGSBEISPIEL (Fichte / PiAb)
# ==============================================================================

sp     <- "PiAb"
H      <- 24.0   # Gesamthöhe [m]
dbh    <- 32.0   # BHD [cm]
d03    <- 26.8   # Durchmesser in 0.3 * H (= 7.2 m) [cm]
d7 <- 27.0 # Durchmesser in 7.0 m Höhe [cm]
dr <- dbh_to_dr(dbh, H, COEF_1PT[[sp]]$dt_max)
p1 <- fit_taper_species_1pt(sp, H, dr)
p_d03 <- fit_taper_species_d03(sp, H, dr, d03)
p_d7 <- fit_taper_species_d7(sp, H, dr, d7)
cat(sprintf("=== Beispiel (%s, H = %.1f m, DBH = %.1f cm) ===\n", sp, H, dbh))
cat(sprintf("1-Punkt : V_mR = %.4f m³ | V_oR = %.4f m³ | h(7 cm mR) = %.2f m\n",
total_volume(p1), total_volume(p1, under_bark = TRUE), height_at_diameter(p1, 7.0)))
cat(sprintf("2-Punkt (d0.3H): V_mR = %.4f m³ | V_oR = %.4f m³ | h(7 cm mR) = %.2f m\n",
total_volume(p_d03), total_volume(p_d03, under_bark = TRUE), height_at_diameter(p_d03, 7.0)))
cat(sprintf("2-Punkt (d7) : V_mR = %.4f m³ | V_oR = %.4f m³ | h(7 cm mR) = %.2f m\n",
total_volume(p_d7), total_volume(p_d7, under_bark = TRUE), height_at_diameter(p_d7, 7.0)))
