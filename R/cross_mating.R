# Multi-generation crossing.
#
# R draws every random quantity here, in the order isqg draws them, and the
# Rust core performs only the deterministic remainder. Keeping
# the draws on R's RNG is what makes set.seed() reproducible and what lets
# tests/testthat/test-isqg-parity.R assert exact agreement with isqg.

#' Citation notice for the crossing pipeline (isqg algorithms), once per session
#'
#' The meiosis / crossing / double-haploid algorithms are ported from isqg
#' (Toledo et al. 2019), so credit it the first time a crossing function runs in
#' a session. An [rlang::inform()] message, silenceable with
#' `suppressMessages()`.
#' @keywords internal
#' @noRd
.cite_isqg <- function() {
  rlang::inform(
    .cite_main("Toledo, F.H., Perez-Rodriguez, P., Crossa, J. and Burgueno, J. ",
               "(2019). isqg: A Binary Framework for in Silico Quantitative ",
               "Genetics. G3 9(8):2425-2428, doi:10.1534/g3.119.400373, when ",
               "using the crossing pipelines (cross, selfcross, ",
               "double_haploid)."),
    .frequency = "once",
    .frequency_id = "simplePHENOTYPES_isqg_citation"
  )
}

#' Draw the randomness for `n_events` whole-genome meiosis events
#'
#' Per event, per chromosome in ascending order:
#'   n_x       ~ rpois(1, L)              L = LAST map position, in Morgans
#'   chiasmata ~ sort(runif(n_x, 0, L))   not drawn when n_x == 0
#'   flip      ~ rbinom(1, 1, 0.5)        ALWAYS drawn, even when n_x == 0
#'
#' `L` is the chromosome's last map position (`cm / 100`), not its span
#' `last - first`: positions are absolute and are not rebased to a zero origin
#' (the isqg convention, DECISION-012). The two agree when the first marker is at
#' 0; otherwise chiasmata upstream of the first marker exist but only toggle the
#' whole chromosome, which the flip absorbs, so the recombination between markers
#' is still Haldane's.
#'
#' The flip is unconditional: skipping it for crossover-free chromosomes would
#' desynchronise every later draw. Returns the flat (event, chromosome)-ordered
#' vectors the Rust core expects.
#'
#' With `interference` `NULL` or `"poisson"` this is exactly the isqg stream
#' above, draw for draw. A `list(nu, p)` (as validated by
#' `.check_interference()`, whose default is the gamma model) switches to the
#' two-pathway gamma model of `.draw_meiosis_interference()`, which has its own
#' stream. Callers resolve the public default before calling this.
#' @keywords internal
#' @noRd
.draw_meiosis <- function(morgans_by_chr, n_events, interference = NULL) {
  if (is.list(interference)) {
    return(.draw_meiosis_interference(morgans_by_chr, n_events,
                                      interference$nu, interference$p))
  }
  # Bind the three generators once: `stats::rpois` re-resolves the namespace on
  # every call, which was a third of the time of this loop. The sequence of RNG
  # calls (rpois, then runif only when k > 0, then rbinom, per chromosome per
  # event) is unchanged, so the stream is bit-identical to isqg's.
  rpois <- stats::rpois
  runif <- stats::runif
  rbinom <- stats::rbinom
  n_chr <- length(morgans_by_chr)
  last <- vapply(morgans_by_chr, function(pos) pos[[length(pos)]], numeric(1))
  n_slots <- n_events * n_chr
  counts <- integer(n_slots)
  flips <- integer(n_slots)
  chiasmata <- vector("list", n_slots)

  slot <- 0L
  for (e in seq_len(n_events)) {
    for (c in seq_len(n_chr)) {
      slot <- slot + 1L
      len <- last[[c]]
      k <- rpois(1L, len)
      if (k > 0L) {
        u <- runif(k, 0, len)
        # sorted ascending (ties are irrelevant); the common k = 1, 2 cases
        # avoid the generic sort
        if (k > 2L) {
          u <- sort.int(u, method = "radix")
        } else if (k == 2L && u[[1L]] > u[[2L]]) {
          u <- u[2:1]
        }
        chiasmata[[slot]] <- u
        counts[[slot]] <- k
      }
      flips[[slot]] <- rbinom(1L, 1L, 0.5)
    }
  }

  list(
    counts    = counts,
    flips     = flips,
    chiasmata = as.numeric(unlist(chiasmata, use.names = FALSE))
  )
}

#' Largest accepted interference shape `nu`
#'
#' Gamma gaps with shape up to 1e6 are still numerically well behaved (relative
#' spread 1/sqrt(nu) = 1e-3); beyond it the model is effectively a fixed spacing
#' and the rate computation can overflow.
#' @keywords internal
#' @noRd
.NU_MAX <- 1e6

#' Default crossover interference model (DECISION-047)
#'
#' AlphaSimR's default (`SimParam` `v = 2.6`, `p = 0`), which approximates
#' Kosambi's map function. Used when neither the `interference` argument nor the
#' option `simplePHENOTYPES.interference` is given.
#' @keywords internal
#' @noRd
.INTERFERENCE_DEFAULT <- list(nu = 2.6, p = 0)

#' Validate and normalise the `interference` argument of the crossing functions
#'
#' Accepted values: `"poisson"` (Poisson chiasmata, no interference, the isqg
#' stream) or a list / named numeric vector with `nu` (a single number in
#' `[1, 1e6]`) and optionally `p` (a single number in `[0, 1]`, default 0).
#' Returns `"poisson"` or `list(nu =, p =)`; both are fixed points, so a value
#' resolved by a scheme and forwarded to [cross()] etc. resolves to itself again.
#'
#' Resolution order: an explicit non-NULL argument, else the package option
#' `simplePHENOTYPES.interference` (read here, once per call, so every function
#' that validates its `interference` argument through this one picks it up),
#' else the default gamma model `.INTERFERENCE_DEFAULT` (`nu = 2.6`, `p = 0`).
#' An invalid option value errors naming the option.
#' @param x the argument as given.
#' @param fn name of the calling function, for the message.
#' @keywords internal
#' @noRd
.check_interference <- function(x, fn = "cross") {
  opt <- is.null(x)
  if (opt) {
    x <- getOption("simplePHENOTYPES.interference")
    if (is.null(x)) return(.INTERFERENCE_DEFAULT)
  }
  # how the value is named in a message: the argument, or the option it came from
  lab <- if (opt) "option `simplePHENOTYPES.interference`" else "`interference`"
  sub <- function(nm) {
    if (opt) paste0("`simplePHENOTYPES.interference$", nm, "`")
    else paste0("`interference$", nm, "`")
  }
  if (is.character(x)) {
    if (length(x) == 1L && !is.na(x) && identical(tolower(x), "poisson")) {
      return("poisson")
    }
    stop(fn, "(): ", lab, " must be \"poisson\" or a list(nu =, p =); got ",
         paste(dQuote(x, FALSE), collapse = ", "), ".", call. = FALSE)
  }
  if (!(is.list(x) || (is.numeric(x) && !is.null(names(x)))) ||
      is.data.frame(x)) {
    stop(fn, "(): ", lab, " must be NULL (the default gamma model, nu = 2.6, ",
         "p = 0), \"poisson\", or a list(nu =, p =) (a named numeric vector ",
         "also works).", call. = FALSE)
  }
  nm <- names(x)
  if (is.null(nm) || anyNA(nm) || any(!nzchar(nm)) || anyDuplicated(nm) ||
      !all(nm %in% c("nu", "p")) || !"nu" %in% nm) {
    stop(fn, "(): ", lab, " must be named with `nu` (required) and ",
         "optionally `p`, e.g. list(nu = 2.6, p = 0).", call. = FALSE)
  }
  num1 <- function(v) {
    is.numeric(v) && length(v) == 1L && is.finite(v)
  }
  nu <- x[["nu"]]
  p <- if ("p" %in% nm) x[["p"]] else 0
  if (!num1(nu) || nu < 1 || nu > .NU_MAX) {
    stop(fn, "(): ", sub("nu"), " must be one finite number in [1, ",
         format(.NU_MAX, scientific = FALSE), "] (the shape of the gamma ",
         "model; 1 is no interference; larger values are numerically ",
         "indistinguishable from a fixed spacing); got ",
         paste(format(nu), collapse = ", "), ".", call. = FALSE)
  }
  if (!num1(p) || p < 0 || p > 1) {
    stop(fn, "(): ", sub("p"), " must be one number in [0, 1] (the share of ",
         "chiasmata from the non-interfering pathway); got ",
         paste(format(p), collapse = ", "), ".", call. = FALSE)
  }
  list(nu = as.numeric(nu), p = as.numeric(p))
}

#' Draw meiosis events under the two-pathway gamma interference model
#'
#' The same return value as the Poisson branch of `.draw_meiosis()` (flat
#' `counts`, `flips`, `chiasmata` in (event, chromosome) order, `chiasmata`
#' sorted within each slot), for a chromosome of last map position `L`
#' (Morgans) and the parameters `nu` (>= 1) and `p` (in [0, 1]).
#'
#' Model (chiasmata on the four-strand bivalent, no chromatid interference):
#'  * the bivalent carries chiasmata at intensity 2 per Morgan, so a gamete,
#'    which takes part in each chiasma independently with probability 1/2,
#'    carries 1 crossover per Morgan on average (the Haldane / isqg convention);
#'  * a fraction `p` of the chiasmata (intensity `2p`) is non-interfering: a
#'    Poisson process;
#'  * the remaining intensity `2(1 - p)` is interfering: a stationary renewal
#'    process whose gaps are Gamma(shape `nu`, rate `2 nu (1 - p)`) (mean gap
#'    `1 / (2 (1 - p))` Morgans);
#'  * the two pathways are independent and their chiasmata superposed.
#'
#' Stationary start: the first interfering chiasma after the chromosome origin
#' is the forward recurrence time of the renewal process, `U * G` with
#' `U ~ Unif(0, 1)` and `G ~ Gamma(nu + 1, rate)` (the interval covering the
#' origin is size-biased, i.e. Gamma(nu + 1), and the origin is uniform in it).
#' Thinning by 1/2 is done per chiasma, and the Poisson pathway is drawn
#' directly at the gamete level (a Poisson process of intensity `2p` thinned by
#' 1/2 is Poisson with intensity `p`). Everything is vectorised over the
#' (event, chromosome) slots.
#' @keywords internal
#' @noRd
.draw_meiosis_interference <- function(morgans_by_chr, n_events, nu, p) {
  n_chr <- length(morgans_by_chr)
  last <- vapply(morgans_by_chr, function(pos) pos[[length(pos)]], numeric(1))
  n_slots <- n_events * n_chr
  len <- rep(last, times = n_events)          # slot = (event - 1) * n_chr + chr
  slot_parts <- list()
  pos_parts <- list()

  # non-interfering pathway: Poisson, gamete-level intensity p per Morgan
  if (p > 0) {
    k <- stats::rpois(n_slots, p * len)
    s <- rep.int(seq_len(n_slots), k)
    slot_parts[[1L]] <- s
    pos_parts[[1L]] <- stats::runif(length(s), 0, len[s])
  }

  # interfering pathway: stationary gamma renewal process on the bivalent,
  # each chiasma kept in the gamete with probability 1/2
  if (p < 1) {
    rate <- nu * (2 * (1 - p))      # stable ordering; nu <= .NU_MAX
    x <- stats::runif(n_slots) * stats::rgamma(n_slots, shape = nu + 1,
                                              rate = rate)
    act <- which(x <= len)
    sl <- vector("list", 0L)
    ps <- vector("list", 0L)
    while (length(act)) {
      sl[[length(sl) + 1L]] <- act
      ps[[length(ps) + 1L]] <- x[act]
      gap <- stats::rgamma(length(act), shape = nu, rate = rate)
      xn <- x[act] + gap
      # safety guard: every renewal step must advance the position, otherwise
      # the loop would never end (a non-positive / non-finite gap)
      if (!all(is.finite(gap)) || !all(gap > 0) || !all(xn > x[act])) {
        stop("interference: a drawn crossover gap is not strictly positive and ",
             "finite (nu = ", format(nu), ", p = ", format(p), "); the draw ",
             "was stopped instead of looping forever. Use a smaller `nu` (at ",
             "most ", format(.NU_MAX, scientific = FALSE), ").", call. = FALSE)
      }
      x[act] <- xn
      act <- act[x[act] <= len[act]]
    }
    sl <- unlist(sl, use.names = FALSE)
    ps <- unlist(ps, use.names = FALSE)
    keep <- stats::runif(length(sl)) < 0.5
    slot_parts[[length(slot_parts) + 1L]] <- sl[keep]
    pos_parts[[length(pos_parts) + 1L]] <- ps[keep]
  }

  slot_id <- unlist(slot_parts, use.names = FALSE)
  pos <- unlist(pos_parts, use.names = FALSE)
  if (is.null(slot_id)) {
    slot_id <- integer(0)
    pos <- numeric(0)
  }
  o <- order(slot_id, pos)
  list(
    counts    = tabulate(slot_id, nbins = n_slots),
    flips     = stats::rbinom(n_slots, 1L, 0.5),
    chiasmata = as.numeric(pos[o])
  )
}

#' Check what is about to be sent to the Rust core
#'
#' The kernel validates everything it receives and returns an error rather than
#' panicking, but a malformed call is cheaper to explain here, where the
#' arguments have names.
#' @keywords internal
#' @noRd
.check_meiosis_call <- function(loci_per_chr, positions, strands, draws, n,
                                events_per) {
  n_loci <- sum(loci_per_chr)
  if (!length(loci_per_chr) || any(loci_per_chr < 1L) ||
      length(positions) != n_loci || any(!is.finite(positions))) {
    stop("Internal error: the chromosome layout does not match the map ",
         "positions.", call. = FALSE)
  }
  for (nm in names(strands)) {
    s <- strands[[nm]]
    if (length(s) != 1L || is.na(s) || nchar(s) != n_loci ||
        !grepl("^[01]*$", s)) {
      stop("The parental strand `", nm, "` must have exactly one 0/1 entry ",
           "per marker (", n_loci, "); the genotypes hold missing or ",
           "out-of-range values.", call. = FALSE)
    }
  }
  n_events <- n * events_per
  if (length(draws$counts) != length(loci_per_chr) * n_events ||
      length(draws$flips) != length(draws$counts) ||
      sum(draws$counts) != length(draws$chiasmata)) {
    stop("Internal error: the drawn meiosis events (", length(draws$counts),
         " counts) do not match ", n, " progeny (", n_events,
         " events x ", length(loci_per_chr), " chromosomes).", call. = FALSE)
  }
  invisible(TRUE)
}

#' Rust layout of a marker map (isqg order, DECISION-012)
#'
#' isqg sorts the map by (chr, pos) and builds BOTH the map and the parental
#' haplotypes in that order, and takes each chromosome's length as its LAST map
#' position in Morgans -- it does not rebase to a zero origin. So:
#'   * markers are ordered by (chr, cm), and the Rust core gets the permutation
#'     `ord` (the caller's index of the marker of each map rank) instead of
#'     reordered strings, returning progeny in the caller's marker order;
#'   * absolute positions `cm / 100` with L = last position (a `(cm - min)/100`
#'     rebase changed both the Poisson mean and the phantom-crossover region
#'     before the first marker, breaking parity on nonzero-origin maps);
#'   * chromosomes are grouped by run length of the sorted labels, which ignores
#'     unused factor levels (they otherwise produced empty chromosomes that
#'     crashed);
#'   * chromosomes are ordered by `.chr_rank()` (numeric-aware, locale-free), so
#'     the random draws do not depend on the storage type of `chr` (integer 1, 2,
#'     10 versus text "1", "10", "2") or on the collation locale.
#' @return `list(ord, by_chr, loci_per_chr, positions)`.
#' @keywords internal
#' @noRd
.meiosis_layout <- function(map) {
  ord <- order(.chr_rank(map$chr), map$cm)
  chr_s <- as.character(map$chr[ord])
  cm_s  <- map$cm[ord]
  grp <- rle(chr_s)$lengths
  list(
    ord          = ord,
    by_chr       = split(cm_s / 100, rep.int(seq_along(grp), grp)),
    loci_per_chr = as.integer(grp),
    positions    = as.numeric(cm_s / 100)
  )
}

#' Run a batch of matings through the Rust core in one call
#'
#' The vectorised entry point behind every crossing function (SPEC-0020 item 2):
#' `.mate()` (one mating: `cross()`, `selfcross()`, `double_haploid()`) and
#' `mate()` (one row per mating) both come here. The matings are the rows of
#' `mating`/`n`/`design`; their meioses are drawn **in row order, each row's
#' draws exactly those `.draw_meiosis()` would make for it alone** (R's RNG
#' stream is consumed row after row), and the Rust core -- which never draws --
#' turns the pooled events into progeny with a single integer-in, integer-out
#' call. A batch is therefore the same computation, draw for draw and bit for
#' bit, as running the rows one after the other; it only avoids the per-call
#' serialisation of the parents to bit strings, the parsing of the progeny back
#' and the pooling of one Population per row.
#'
#' @param map the shared marker map.
#' @param strands integer matrix, markers (in `map` order) by parental strands,
#'   0/1; may carry column names (used in error messages).
#' @param mating integer matrix, one row per mating, columns the strand indices
#'   (into `strands`) of `p1_cis, p1_trans, p2_cis, p2_trans`.
#' @param n progeny per mating (integer vector).
#' @param design `"cross"`, `"selfcross"` or `"dh"` per mating.
#' @param interference `NULL` or a validated `list(nu, p)`.
#' @return `list(cis, trans, rng_state, rng_after, draws)`: the progeny strands
#'   (integer matrices, markers by progeny, mating after mating, no dimnames)
#'   and, per mating, the RNG state before and after its draws and the draws.
#' @keywords internal
#' @noRd
.mate_many <- function(map, strands, mating, n, design, interference = NULL) {
  n_mating <- length(n)
  lay <- .meiosis_layout(map)
  if (!is.integer(strands)) storage.mode(strands) <- "integer"
  if (anyNA(strands) || any(strands != 0L & strands != 1L)) {
    j <- which(colSums(is.na(strands) | (strands != 0L & strands != 1L)) > 0L)[1L]
    nm <- if (!is.null(colnames(strands))) colnames(strands)[j] else paste0("#", j)
    stop("The parental strand `", nm, "` must have exactly one 0/1 entry ",
         "per marker (", nrow(strands), "); the genotypes hold missing or ",
         "out-of-range values.", call. = FALSE)
  }
  events_per <- ifelse(design == "dh", 1L, 2L)

  # The RNG state the meioses are drawn from identifies each mating in the
  # pedigree keys (two matings whose draws happen to coincide, e.g. on a 0 cM
  # map, still get distinct keys); reading it draws nothing.
  draws <- vector("list", n_mating)
  state <- vector("list", n_mating)
  after <- vector("list", n_mating)
  for (k in seq_len(n_mating)) {
    state[k] <- list(.Random.seed_safe())
    draws[[k]] <- .draw_meiosis(lay$by_chr, n[[k]] * events_per[[k]],
                                interference)
    after[k] <- list(.Random.seed_safe())
  }
  pooled <- if (n_mating == 1L) draws[[1L]] else list(
    counts    = unlist(lapply(draws, `[[`, "counts"), use.names = FALSE),
    flips     = unlist(lapply(draws, `[[`, "flips"), use.names = FALSE),
    chiasmata = unlist(lapply(draws, `[[`, "chiasmata"), use.names = FALSE)
  )
  .check_meiosis_call(lay$loci_per_chr, lay$positions, list(), pooled,
                      sum(n * events_per), 1L)

  res <- mate_many_core(
    loci_per_chr = lay$loci_per_chr,
    positions    = lay$positions,
    order        = lay$ord,
    strands      = strands,
    n_strands    = ncol(strands),
    mating       = as.integer(t(mating)),
    design       = design,
    n_prog       = as.integer(n),
    chiasmata    = pooled$chiasmata,
    counts       = pooled$counts,
    flips        = pooled$flips
  )
  total <- sum(n)
  cis <- res$cis
  trans <- res$trans
  dim(cis) <- dim(trans) <- c(nrow(strands), total)
  list(cis = cis, trans = trans, rng_state = state, rng_after = after,
       draws = draws)
}

#' Run one mating design through the Rust core
#' @keywords internal
#' @noRd
.mate <- function(p1, p2, n, design, seed, origin, prefix, interference = NULL) {
  .cite_isqg()
  n <- .validate_count(n, "n", minimum = 1L)
  seed <- .validate_seed(seed)
  interference <- .check_interference(
    interference, c(cross = "cross", selfcross = "selfcross",
                    dh = "double_haploid")[[design]])

  # a self or doubled haploid has one parent (p2 is p1): nothing to compare
  if (design == "cross") {
    if (!.same_map(p1$map, p2$map)) {
      stop("The two parents carry different marker maps; they must come from ",
           "the same Population.", call. = FALSE)
    }
    .check_orientation(p1$map, p2$map)
  }

  map <- p1$map
  if (!is.null(seed)) {
    # the ambient RNG is restored on exit: a seeded call must not disturb the
    # caller's stream
    old_seed <- .Random.seed_safe()
    on.exit(.restore_seed(old_seed), add = TRUE)
    set.seed(seed)
  }

  # Ask for haplotypes, not genotypes. A -1/0/1 genotype cannot express the
  # phase of a heterozygote, so deriving progeny strands from one would give an
  # F1 - heterozygous at every locus - a fictitious all-allele-1 / all-allele-2
  # pair, and every later generation would recombine haplotypes that never
  # existed.
  if (design == "cross") {
    strands <- cbind(p1_cis = p1$cis[, 1], p1_trans = p1$trans[, 1],
                     p2_cis = p2$cis[, 1], p2_trans = p2$trans[, 1])
    idx <- matrix(1:4, nrow = 1L)
  } else {
    # a self or doubled haploid has one parent: p2 is p1
    strands <- cbind(p1_cis = p1$cis[, 1], p1_trans = p1$trans[, 1])
    idx <- matrix(c(1L, 2L, 1L, 2L), nrow = 1L)
  }
  res <- .mate_many(map, strands, idx, n, design, interference)

  ids <- paste0(prefix, seq_len(n))
  cis <- res$cis
  trans <- res$trans
  dimnames(cis) <- dimnames(trans) <- list(map$snp, ids)

  # Pedigree bookkeeping only; it draws nothing, so the RNG stream is unchanged.
  mp <- .mating_pedigree(p1, p2, design,
                         list(rng_state = res$rng_state[[1L]],
                              rng_after = res$rng_after[[1L]],
                              draws = res$draws[[1L]]), ids)
  .new_population(map, cis, trans, ids, origin, keys = mp$keys,
                  pedigree = mp$pedigree, trait = .shared_trait(list(p1, p2)))
}

#' Cross two individuals
#'
#' Produces `n` progeny from a biparental cross. Each progeny receives one
#' recombinant gamete from each parent, so the two parents contribute one
#' homologue apiece.
#'
#' Each gamete carries on average one crossover per Morgan of a chromosome's
#' length. By default their spacing follows the gamma model of crossover
#' interference (`nu = 2.6`, `p = 0`, AlphaSimR's default; see the section
#' "Crossover interference"). With `interference = "poisson"` recombination
#' follows the count-location model of isqg: the number of crossovers on
#' a chromosome is Poisson with mean equal to its length in Morgans, and their
#' positions are uniform along it. That length is the chromosome's **last** map
#' position (`cm / 100`), not its span `max(cm) - min(cm)`: positions are used as
#' given and are not rebased to a zero origin (the isqg convention). The two
#' agree when a chromosome's first marker is at 0; when it is not, the extra
#' crossovers fall upstream of the first marker and only swap the whole
#' chromosome, so the recombination fraction between markers is still
#' Haldane's, \eqn{(1 - e^{-2d})/2}. Chromosomes assort independently. The
#' genetic map is taken from the `cm` column of the population's marker map, so
#' it must not be missing - see [synthetic_map()] if you only have physical
#' positions.
#'
#' Both parents must carry the same marker map (marker names, chromosomes and
#' positions; the `allele` column is not part of it). The dosages are relative
#' to the allele coded `+1`, which [as_numeric()] chooses per data set; crossing
#' populations built from **separately** converted panels can therefore mix up
#' the alleles. Convert the panels together, or with
#' `as_numeric(method = "reference", ref_allele = )`. Where both populations
#' record the `allele` column, a marker whose alleles are listed in opposite
#' order draws a warning and markers with no allele in common an error (see
#' [as_population()]).
#'
#' Chromosomes are processed, and their random draws consumed, in a canonical
#' order that does not depend on the storage type of `chr` or on the locale (see
#' [as_population()]).
#'
#' @section Crossover interference:
#' By default (`interference = NULL`, with the option below unset) crossovers
#' follow a two-pathway gamma model of interference with `nu = 2.6` and
#' `p = 0`: AlphaSimR's default (its `SimParam` fields `v` and `p`), which
#' approximates Kosambi's map function. Give `interference = list(nu = , p = )`
#' for other values, or `interference = "poisson"` for Poisson crossovers (no
#' interference), whose random draws are exactly isqg's. Before version
#' 2.0.0.9003 Poisson was the default; seeded results of every function that runs
#' meiosis changed with the new default (see `NEWS.md`). The gamma model:
#'
#' * The four-strand bivalent carries chiasmata at an average of 2 per Morgan.
#'   A gamete takes part in each chiasma independently with probability 1/2
#'   (no chromatid interference), so it carries one crossover per Morgan on
#'   average: **the genetic map (`cm`) keeps its meaning for every `nu` and
#'   `p`**, as under Haldane.
#' * A share `p` of the chiasmata (intensity \eqn{2p} per Morgan) is
#'   non-interfering: a Poisson process.
#' * The rest (intensity \eqn{2(1 - p)}) is interfering: a stationary renewal
#'   process whose gaps are gamma distributed with shape `nu` and rate
#'   \eqn{2 \nu (1 - p)} per Morgan (mean gap \eqn{1 / (2 (1 - p))} Morgans).
#'   `1 <= nu <= 1e6` is the interference strength (larger values are rejected:
#'   the gamma gaps are then numerically a fixed spacing); `nu = 1` is
#'   exponential gaps, i.e. no interference. The first chiasma is drawn from the stationary
#'   (equilibrium) distribution, so the process does not "start" at the
#'   chromosome end.
#' * The two pathways are independent; the gamete's crossovers are the union.
#'
#' The recombination fraction between two loci \eqn{d} Morgans apart is then
#' \eqn{r(d) = [1 - P_0(d)] / 2}, with \eqn{P_0(d)} the probability of no
#' chiasma in the interval: \eqn{P_0(d) = e^{-2pd} \{1 - F_{\nu+1}(y) -
#' (y / \nu) [1 - F_\nu(y)]\}}, \eqn{y = 2 \nu (1 - p) d}, \eqn{F_a} the
#' Gamma(`a`, 1) distribution function. With `nu = 1`, or `p = 1`, the model is
#' Poisson in distribution (Haldane), although it then uses its own random
#' stream, not isqg's. `p` is in `[0, 1]`; `nu` must be in `[1, 1e6]` (negative
#' interference is not modelled). The gamma model of interference is that of
#' McPeek and Speed (1995) and the two-pathway extension that of Housworth and
#' Stahl (2003) (see References; the formulas above were derived and are checked
#' numerically in this package's tests, not copied from either paper or from
#' AlphaSimR). The draws are made in R; the Rust core only applies the drawn
#' crossovers and is unchanged.
#'
#' To use one interference model for a whole session or scheme without passing
#' `interference =` to every call, set the option `simplePHENOTYPES.interference`
#' to `"poisson"` (the old default, e.g. to reproduce results of earlier
#' versions) or to a `list(nu = , p = )` (`NULL`, the default, is the gamma
#' model above). An `interference` argument that is `NULL` is then replaced by the option, in
#' [cross()], [selfcross()], [double_haploid()], [mate()], [crossbreed()] and in
#' every function that forwards it ([single_seed_descent()], [bulk()],
#' [pedigree()], [recurrent_selection()], [cross_usefulness()],
#' [combining_ability()], [progeny_test()]), so the precedence is: an explicit
#' non-`NULL` argument, then the option, then the default gamma model. The option
#' is validated by the same rules as the argument, and an invalid value is an error
#' that names the option. A call overrides the option with an explicit value
#' (`interference = "poisson"` or a list). With the option set, the draws are
#' exactly those made when the same value is passed to every call.
#'
#' @param mother,father single-individual `Population`s (use `[` to select one).
#'   Their roles are symmetric apart from which homologue a progeny inherits
#'   first; there is no sex-specific recombination. Crossing an individual with
#'   itself is a self: it draws what [selfcross()] draws and the pedigree records
#'   it as one (`design = "self"`, see [parentage()]).
#' @param n number of progeny.
#' @param seed optional RNG seed. All randomness is drawn in R, so `set.seed()`
#'   before the call works equally well. With a `seed` the caller's RNG state is
#'   restored on exit (a seeded call does not disturb the ambient stream); with
#'   `seed = NULL` the draws consume the ambient stream.
#' @param interference crossover interference model (see the section
#'   "Crossover interference"). `NULL` (default): the option
#'   `simplePHENOTYPES.interference` if set, else the gamma model with
#'   `nu = 2.6`, `p = 0` (AlphaSimR's default). `"poisson"`: Poisson crossovers,
#'   no interference, the isqg random stream (the default before 2.0.0.9003).
#'   `list(nu = , p = )`: the two-pathway gamma model with these values;
#'   `1 <= nu <= 1e6` is the interference strength (1 = none), `p` in `[0, 1]`
#'   (default 0 when omitted) the share of chiasmata that do not interfere. The
#'   expected number of crossovers per Morgan is the same under every model.
#' @return A `Population` of `n` progeny.
#' @seealso [selfcross()], [double_haploid()], [as_population()]
#' @references
#' Toledo, F.H., Perez-Rodriguez, P., Crossa, J. and Burgueno, J. (2019). isqg:
#' A Binary Framework for in Silico Quantitative Genetics. \emph{G3
#' Genes|Genomes|Genetics} 9(8), 2425--2428. \doi{10.1534/g3.119.400373}
#'
#' McPeek, M.S. and Speed, T.P. (1995). Modeling interference in genetic
#' recombination. \emph{Genetics} 139(2), 1031--1044.
#' \doi{10.1093/genetics/139.2.1031}
#'
#' Housworth, E.A. and Stahl, F.W. (2003). Crossover interference in humans.
#' \emph{American Journal of Human Genetics} 73(1), 188--197.
#' \doi{10.1086/376610}
#' @export
#' @examples
#' data("SNP55K_maize282_maf04")
#' pop <- as_population(SNP55K_maize282_maf04, individuals = c("33-16", "38-11"))
#' f1 <- cross(pop[1], pop[2], n = 5, seed = 1)
#' f1
cross <- function(mother, father, n = 1, seed = NULL, interference = NULL) {
  .check_single(mother, "mother")
  .check_single(father, "father")
  .mate(mother, father, n, "cross", seed,
        origin = paste0("cross(", mother$ids, " x ", father$ids, ")"),
        prefix = "prog_", interference = interference)
}

#' Self-pollinate an individual
#'
#' Produces `n` progeny by selfing: both gametes come from independent meioses
#' of the same individual. Selfing a heterozygous individual halves
#' heterozygosity each generation, so repeated selfing drives a line toward
#' homozygosity.
#'
#' @inheritParams cross
#' @param parent a single-individual `Population`.
#' @return A `Population` of `n` progeny.
#' @seealso [cross()], [double_haploid()]
#' @references
#' Toledo, F.H., Perez-Rodriguez, P., Crossa, J. and Burgueno, J. (2019). isqg:
#' A Binary Framework for in Silico Quantitative Genetics. \emph{G3
#' Genes|Genomes|Genetics} 9(8), 2425--2428. \doi{10.1534/g3.119.400373}
#' @export
#' @examples
#' data("SNP55K_maize282_maf04")
#' pop <- as_population(SNP55K_maize282_maf04, individuals = c("33-16", "38-11"))
#' f1 <- cross(pop[1], pop[2], n = 1, seed = 1)
#' f2 <- selfcross(f1, n = 10, seed = 2)
#' f2
selfcross <- function(parent, n = 1, seed = NULL, interference = NULL) {
  .check_single(parent, "parent")
  .mate(parent, parent, n, "selfcross", seed,
        origin = paste0("selfcross(", parent$ids, ")"),
        prefix = "self_", interference = interference)
}

#' Produce doubled haploids from an individual
#'
#' Produces `n` doubled-haploid progeny: a single recombinant gamete is drawn
#' and then doubled, so every individual is completely homozygous at every
#' marker. This is the one-generation route to a fully inbred line, and the
#' result contains no heterozygotes at all.
#'
#' @section Many parents in one call:
#' With `parent` a `Population` of several individuals **and `n` given
#' explicitly**, `n` doubled haploids are made from each parent in one pass
#' through the Rust core (`mate_many_core`, one preallocated output). The meioses
#' are drawn parent after parent, so under one seed the progeny, pedigree keys
#' and ids are exactly those of `do.call(c, lapply(seq_len(k),
#' function(i) double_haploid(parent[i], n)))`, without the per-call overhead and
#' the pooling copy. The result is one `Population` of `n * k` individuals, parent
#' by parent, with `origin` `"double_haploid(<k> parents)"`. Without an explicit
#' `n`, a many-individual `parent` is still an error. For other mating designs
#' per row use [mate()] with a plan.
#'
#' @inheritParams selfcross
#' @return A `Population` of `n` fully homozygous progeny.
#' @seealso [cross()], [selfcross()]
#' @references
#' Toledo, F.H., Perez-Rodriguez, P., Crossa, J. and Burgueno, J. (2019). isqg:
#' A Binary Framework for in Silico Quantitative Genetics. \emph{G3
#' Genes|Genomes|Genetics} 9(8), 2425--2428. \doi{10.1534/g3.119.400373}
#' @export
#' @examples
#' data("SNP55K_maize282_maf04")
#' pop <- as_population(SNP55K_maize282_maf04, individuals = c("33-16", "38-11"))
#' f1 <- cross(pop[1], pop[2], n = 1, seed = 1)
#' dh <- double_haploid(f1, n = 10, seed = 3)
#' # No heterozygotes by construction:
#' any(dosages(dh) == 0)
double_haploid <- function(parent, n = 1, seed = NULL, interference = NULL) {
  .check_population(parent)
  # several parents are made one call each only when `n` is given explicitly,
  # so a bare double_haploid(pop) on a many-individual pop still errors
  if (!missing(n) && n_individuals(parent) > 1L) {
    return(.double_haploid_many(parent, n, seed, interference))
  }
  .check_single(parent, "parent")
  .mate(parent, parent, n, "dh", seed,
        origin = paste0("double_haploid(", parent$ids, ")"),
        prefix = "dh_", interference = interference)
}

#' Doubled haploids of every individual of a Population, in one Rust call
#'
#' Same draws, keys, ids and pedigree as pooling `double_haploid(pop[i], n)` over
#' `i` with `c()` under one seed (see `.mate_many()`).
#' @keywords internal
#' @noRd
.double_haploid_many <- function(pop, n, seed, interference) {
  .cite_isqg()
  n <- .validate_count(n, "n", minimum = 1L)
  seed <- .validate_seed(seed)
  interference <- .check_interference(interference, "double_haploid")
  pop <- .ensure_pedigree(pop)
  k <- n_individuals(pop)
  if (!is.null(seed)) {
    old_seed <- .Random.seed_safe()
    on.exit(.restore_seed(old_seed), add = TRUE)
    set.seed(seed)
  }
  map <- pop$map
  # strands: cis_1, trans_1, cis_2, trans_2, ...
  strands <- cbind(pop$cis, pop$trans)[, c(rbind(seq_len(k), k + seq_len(k)))]
  idx <- cbind(2L * seq_len(k) - 1L, 2L * seq_len(k))[, c(1L, 2L, 1L, 2L)]
  res <- .mate_many(map, strands, idx, rep(n, k), rep("dh", k), interference)

  own <- paste0("dh_", seq_len(n))
  ids <- make.unique(rep(own, k), sep = "_")
  cis <- res$cis
  trans <- res$trans
  dimnames(cis) <- dimnames(trans) <- list(map$snp, ids)
  mp <- lapply(seq_len(k), function(i) {
    p <- pop[i]
    .mating_pedigree(p, p, "dh",
                     list(rng_state = res$rng_state[[i]],
                          rng_after = res$rng_after[[i]],
                          draws = res$draws[[i]]), own)
  })
  keys <- unlist(lapply(mp, `[[`, "keys"), use.names = FALSE)
  ped <- do.call(.pedigree_union, lapply(mp, `[[`, "pedigree"))
  .new_population(map, cis, trans, ids, paste0("double_haploid(", k, " parents)"),
                  keys = keys, pedigree = .pedigree_relabel(ped, keys, ids),
                  trait = pop$trait)
}
