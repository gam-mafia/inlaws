# Render the archived experiment with base R. No JavaScript or network needed.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
read <- function(name) read.csv(file.path(args[1L], paste0(name, ".csv")))
a <- read("accuracy")
f <- read("fits")
p <- read("population")
r <- read("ranks")
b <- read("large")
stopifnot(identical(b$rule, c("product7", "nested4")))
label <- function(x) {
  x <- sub("^product", "Product ", x)
  x <- sub("^sparse", "Sparse L", x)
  x <- sub("^nested", "Nested L", x)
  x <- sub("^qmc", "Sobol ", x)
  x <- sub("^reflect", "Reflected ", x)
  x <- sub("basic", " basic", x)
  sub("laplace", "Laplace", x)
}
shade <- function(x) ifelse(x == "nested4", ' class="focus"', "")
table_html <- function(headings, rows) {
  c('<div class="scroll"><table><thead><tr>',
    sprintf("<th>%s</th>", headings), "</tr></thead><tbody>",
    rows, "</tbody></table></div>")
}

# Horizontal log axis for the different error scales. Numerical labels
# keep the plot readable to users who cannot distinguish colours.
chart <- function(j) {
  key <- names(metrics)[j]
  value <- a[[key]]
  keep <- which(is.finite(value))
  ix <- keep[order(value[keep])]
  xx <- function(v) 160 + 376 * (log10(v) + 8) / 8
  yy <- function(i) 20 + i * 25
  x <- xx(value[ix])
  y <- yy(seq_along(ix))
  x0 <- xx(10^seq(-8, 0, 2L))
  bot <- max(y) + 16
  col <- ifelse(startsWith(a$rule[ix], "nested"), "#00746d",
         ifelse(startsWith(a$rule[ix], "product"), "#203e61", "#b25327"))
  c(sprintf('<div class="plot" id="p%d"><svg viewBox="0 0 640 %d" role="img" aria-label="Maximum absolute error in %s">',
            j, bot + 8, metrics[j]),
    sprintf('<path d="M%.1f 25V%d" stroke="#d7dddc"/><text x="%.1f" y="15" text-anchor="middle">%s</text>',
            x0, bot, x0, c("10⁻⁸", "10⁻⁶", "10⁻⁴", "10⁻²", "1")),
    sprintf('<g><title>%d integration points</title><path d="M160 %d H%.2f" stroke="%s" stroke-width="2"/>
      <circle cx="%.2f" cy="%d" r="4" fill="%s"/>
      <text x="5" y="%d">%s</text><text x="632" y="%d" text-anchor="end">%0.2e</text></g>',
      a$points[ix], y, x, col, x, y, col, y + 4, label(a$rule[ix]), y + 4, value[ix]),
    "</svg></div>")
}
metrics <- c(max_logmass = "Log mass", l1 = "Gradient", l2 = "Hessian", l3 = "Third derivatives")
id <- seq_along(metrics)
keys <- paste0(f$method, f$order)
alerts <- ifelse(nzchar(f$warnings), " *", "")
rank_rows <- subset(r, rank > 3 & rule %in% c("product7", "nested5", "nested6", "qmc8192"))
pop <- p[p$rule %in% c("laplace", "product7", "nested4", "qmc512"), ]
writeLines(c(
'<!doctype html><html lang="en"><head><meta charset="utf-8">',
'<meta name="viewport" content="width=device-width, initial-scale=1">',
'<title>Stage 8b • Comparing factor integration rules</title>',
'<style>
*{box-sizing:border-box}body{max-width:950px;margin:auto;padding:30px 16px 48px;background:#f4f4ef;color:#183748;font:15px/1.53 system-ui,sans-serif}
h1,h2{font:400 clamp(30px,5vw,43px)/1.12 Georgia,serif;margin:8px 0 12px}h2{font-size:27px}
section{padding:clamp(16px,3vw,26px);background:white;border:1px solid #d5dddd;border-radius:12px;margin:16px 0}
p,footer{margin:8px 0 13px;color:#405966}small,footer{font-size:13px}b,.focus{color:#006963;font-weight:650}
.scroll{overflow:auto}table{width:100%;border-collapse:collapse;white-space:nowrap;font-variant-numeric:tabular-nums}
th,td{text-align:right;border-top:1px solid #dce4e5;padding:7px 10px}th:first-child{text-align:left}
thead th{border:0;font-size:13px}tbody th{font-weight:550}.focus{background:#eff8f5}
input{position:absolute;opacity:0}label{cursor:pointer;display:inline-block;padding:6px 12px;border:1px solid #94aaaa;border-radius:6px;margin:3px 4px 8px 0}
input:checked+label{background:#193e4c;color:white}input:focus-visible+label{outline:2px solid #b25627}
.plot{display:none;overflow:auto}svg{display:block;width:100%;min-width:500px;max-width:760px;margin:auto}
text{font:13px system-ui;fill:#253f51;font-variant-numeric:tabular-nums}g:hover text{font-weight:bold}',
sprintf("#m%d:checked~#p%d{display:block}", id, id),
'</style></head><body>',
'<b>INLAWS &nbsp; / &nbsp; STAGE 8b</b><h1>How many points does the factor integral need?</h1>',
'<p>Each rule integrates the same joint multinomial count mass over independent sample effects. The main comparison uses three residual factors, 30 categories and 105 synthetic samples.</p>',
'<section><h2>Complete fit with 29 smooths</h2>',
'<p>The nested sparse grid uses 297 points per sample. The current product rule uses 343. Both EFS fits used four threads.</p>',
table_html(c("Rule", "Seconds", "Iterations", "Joint log likelihood¹", "Common SD", "Total EDF"),
  sprintf('<tr%s><th>%s</th><td>%.1f</td><td>%d</td><td>%.6f</td><td>%.6f</td><td>%.4f</td></tr>',
          shade(b$rule), label(b$rule), b$seconds, b$iterations, b$loglik11, b$sigma, b$edf)),
sprintf('<p>Maximum relative change in smoothing parameters <b>%.3g%%</b>. Relative change in the fitted log-ratio covariance <b>%.3g%%</b>.</p>',
        100 * b$max_relative_sp[2], 100 * b$relative_cov[2]),
if ("peak_mib" %in% names(b))
  sprintf('<p>Peak resident memory for the whole process was <b>%.0f MiB</b> for the product rule and <b>%.0f MiB</b> for the nested prototype.</p>',
          b$peak_mib[1], b$peak_mib[2]),
'<small>¹ Both fitted models were rescored with 11 points per axis. Each timing is one run.</small></section>',
'<section><h2>Integration error at the same coefficients</h2>',
'<p>Select a quantity to sort the rules by their largest absolute error. Shorter lines mean closer agreement. Hover for point counts.</p>',
sprintf('<input type="radio" name="metric" id="m%d" %s><label for="m%d">%s</label>',
        id, ifelse(id == 1L, "checked", ""), id, metrics),
unlist(lapply(id, chart)),
'<p><small>Log masses use all 105 samples and an 11³ reference. Derivatives use three selected samples and a 15³ reference. Laplace is included only for log masses. These references also have integration error.</small></p></section>',
'<section><h2>Can integration change estimated covariance?</h2>',
'<p>All possible outcomes for four categories, with known logit means and loading directions. Each entry is the fitted covariance multiplier that maximises the population objective. The target is 1.</p>',
table_html(c("Rule", "Total 3", "Total 8", "Total 15"),
  vapply(unique(pop$rule), function(k) {
    vals <- pop$covariance_scale[pop$rule == k]
    sprintf('<tr%s><th>%s</th><td>%.6f</td><td>%.6f</td><td>%.6f</td></tr>',
            shade(k), label(k), vals[1], vals[2], vals[3])
  }, "")),
'<p><small>This controlled scale experiment isolates one approximation effect. The size of the effect depends on the means, loadings and sample total.</small></p></section>',
'<section><h2>Small REML fits</h2><p>Six categories, 48 samples, one smooth. Changes are relative to the 11³ product fit. Times are medians of three runs.</p>',
table_html(c("Rule", "Points", "Seconds", "Smoothing change", "Covariance change"),
  sprintf('<tr%s><th>%s%s</th><td>%d</td><td>%.2f</td><td>%+.3g%%</td><td>%.3g%%</td></tr>',
          shade(keys), label(keys), alerts, f$points, f$seconds, 100 * f$relative_sp, 100 * f$relative_cov)),
'<p><small>* The inner optimiser reported a failed step despite outer convergence. Sobol 128 also raised a quadrature warning.</small></p></section>',
'<section><h2>What happens at higher rank?</h2><p>Maximum absolute errors over 12 samples at fixed loading matrices. The reference uses 11 points per axis. The score includes derivatives for every mean and loading.</p>',
with(rank_rows, table_html(c("Factors", "Rule", "Points", "Log mass", "Score", "Rotation¹"),
  sprintf('<tr><th>%d</th><td>%s</td><td>%d</td><td>%.2e</td><td>%.2e</td><td>%.2e</td></tr>',
          rank, label(rule), points, max_logmass, max_score, max_rotation))),
'<p><small>¹ Largest absolute change in log mass after an orthogonal rotation. Four and five factors are integration experiments only.</small></p></section>',
'<footer>Development benchmarks on arm64 macOS. All samples are synthetic. Covariance changes use relative Frobenius norms. The package family API is unchanged by these experiments.</footer></body></html>'
), args[2L], useBytes = TRUE)
