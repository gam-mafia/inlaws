# Render without the fitted model or any third-party plotting packages.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
read <- function(name) read.csv(file.path(args[1L], paste0(name, ".csv")))
L <- read("loadings")
U <- read("scores")
fit <- read("recovery")
time <- read("timings")
sens <- read("sensitivity")
rows <- read("row-masses")
stopifnot(nrow(fit) == 1L, nrow(U) == 3L * fit$n, nrow(L) == 3L * fit$J)

scatter <- function(d, axis, sample = FALSE) {
  d <- d[d$axis == axis, ]
  x <- d$truth
  y <- d$estimate
  se <- if (sample) d$conditional_sd else 0
  half <- 1.05 * max(abs(x), abs(y) + se)
  unit <- if (sample) 1 else 0.25
  lim <- ceiling(half / unit) * unit
  xx <- function(v) 194 + v * 135 / lim
  yy <- function(v) 153 - v * 135 / lim
  t <- c(-lim, -lim / 2, 0, lim / 2, lim)
  id <- if (sample) paste("Sample", d$sample) else d$category
  name <- if (sample) "Sample scores" else "Centred loadings"
  paste0('<div><h3>', name, ' <span>r = ', sprintf("%.3f", cor(x, y)), '</span></h3>',
         '<svg viewBox="0 0 360 340" role="img" aria-label="', name, ' on axis ', axis, '">',
         paste(sprintf('<path class="grid" d="M%.1f 18v270M59 %.1fh270"/>
           <text x="%.1f" y="306">%g</text><text x="35" y="%.1f">%g</text>',
           xx(t), yy(t), xx(t), t, yy(t) + 4, t), collapse = ""),
         '<path d="M59 288 L329 18" stroke="#b25627" stroke-dasharray="5 3"/>',
         '<text x="194" y="332">Simulated</text>',
         '<text transform="translate(11 153) rotate(-90)">Estimated</text>',
         if (sample) paste(sprintf('<path class="sd" d="M%.2f %.2f V%.2f"/>',
                  xx(x), yy(y - se), yy(y + se)), collapse = ""),
         paste(sprintf('<circle cx="%.2f" cy="%.2f" r="3.3"><title>%s &#183; simulated %.3f, estimated %.3f</title></circle>',
                       xx(x), yy(y), id, x, y), collapse = ""),
         '</svg></div>')
}
axes <- vapply(1:3, function(k)
  paste0('<div class="pair" id="axis', k, '">', scatter(L, k), scatter(U, k, TRUE), '</div>'), "")
sensitivity <- vapply(unique(sens$nodes), function(k) {
  x <- sens[sens$nodes == k, ]
  stopifnot(identical(x$component, paste0("l", 0:3)))
  paste0("<tr><th>", k, "</th><td>", k^3, "</td>",
         paste(sprintf("<td>%.2e</td>", x$max_abs), collapse = ""), "</tr>")
}, "")
peak <- function(mode, k) time$peak_MiB[time$mode == mode & time$nodes == k]
writeLines(c(
'<!doctype html><html lang="en"><head><meta charset="utf-8">',
'<meta name="viewport" content="width=device-width, initial-scale=1">',
'<title>Three residual factors in multinomial logistic-normal GAMs</title>',
'<style>
*{box-sizing:border-box}body{max-width:980px;margin:0 auto;padding:32px 16px;color:#183748;background:#f4f4ef;font:15px/1.53 system-ui,sans-serif}
h1,h2{font:400 clamp(30px,5vw,44px)/1.12 Georgia,serif;margin:10px 0 12px}h2{font-size:27px}
h3{margin:12px 0 0;font-size:16px}span{float:right;color:#006963;font-weight:600}
p,footer{margin:5px 0 13px;color:#445e6b}small,footer{font-size:13px}b{color:#006963}
section{padding:clamp(16px,3vw,26px);background:white;border:1px solid #d5dddd;border-radius:12px;margin:16px 0}
.pair{display:none;grid-template-columns:repeat(2,minmax(0,1fr));gap:26px;margin-top:8px}
#a1:checked~#axis1,#a2:checked~#axis2,#a3:checked~#axis3{display:grid}
input[type=radio]{position:absolute;opacity:0}label{cursor:pointer;display:inline-block}
input[type=radio]+label{padding:7px 14px;border:1px solid #94aaaa;border-radius:6px;margin:2px 6px 6px 0}
input[type=radio]:checked+label{background:#193e4c;color:white}input:focus-visible+label{outline:2px solid #b25627}
#sd{accent-color:#006963;margin-left:10px}#sd:not(:checked)~.pair .sd{display:none}
svg{display:block;width:100%}text{font:11px system-ui;fill:#395463;text-anchor:middle}
circle{fill:#006963;fill-opacity:.78}circle:hover{fill:#b25627;fill-opacity:1}.grid{stroke:#dde5e4}.sd{stroke:#398982;opacity:.56}
.scroll{overflow:auto}table{width:100%;border-collapse:collapse;white-space:nowrap;font-variant-numeric:tabular-nums}
th,td{text-align:right;border-top:1px solid #dce4e5;padding:9px 10px}th:first-child{text-align:left}
thead th{border:0;font-size:13px}tbody th{font-weight:550}
@media(max-width:640px){.pair{grid-template-columns:1fr;gap:12px}}
</style></head><body>',
'<b>INLAWS &nbsp; / &nbsp; STAGE 8a</b><h1>How well did the three factors recover the simulated variation?</h1>',
sprintf('<p>One synthetic data set with %d categories, %d samples and %.1f%% zero counts. The REML fit used EFS to select %d smoothing parameters.</p>',
        fit$J, fit$n, 100 * fit$zero_fraction, fit$smooths),
'<section><h2>Fitted and simulated axes</h2>',
'<p>Procrustes alignment puts the fitted loadings and scores on the simulated axes. The dashed line marks perfect agreement. Hover over a point for its values.</p>',
sprintf('<input type="radio" name="axis" id="a%d" %s><label for="a%d">Axis %d</label>',
        1:3, c("checked", "", ""), 1:3, 1:3),
'<input type="checkbox" id="sd" checked><label for="sd">Show one conditional SD</label>',
axes,
'<p><small>The bars show uncertainty in each sample score given its counts and the fitted coefficients. They omit uncertainty in the coefficients.</small></p>',
sprintf('<p>Centred loadings correlated %.3f with the truth. The common SD was %.3f versus %.2f simulated. Relative error in the centred logit covariance was %.1f%% by Frobenius norm.</p>',
        fit$loading_cor, fit$sd, fit$sd_true, 100 * fit$relative_cov_error),
'</section><section><h2>Quadrature sensitivity</h2>',
sprintf('<p>Across all %d samples, the largest change in log mass from seven to eleven nodes per axis was %.2e. Third derivatives were more sensitive.</p>',
        nrow(rows), max(rows$abs_diff)),
'<div class="scroll"><table><thead><tr><th>Nodes / axis</th><th>Points</th><th>Log mass</th><th>Gradient</th><th>Hessian</th><th>Third partials</th></tr></thead><tbody>',
sensitivity, '</tbody></table></div>',
'<p><small>Maximum absolute differences from 15 nodes per axis at the fitted predictors, using the lowest and highest totals and the sample with the largest change in log mass. The reference is itself a numerical approximation.</small></p>',
'</section><section><h2>Memory at 70 categories</h2>',
sprintf('<p>For one sample at eleven nodes per axis, splitting the grid reduced peak resident memory from %.0f to %.0f MiB. At seven nodes the whole grid used %.0f MiB and the split grid used %.0f MiB. The default keeps the smaller grid together.</p>',
        peak("whole", 11), peak("sliced", 11), peak("whole", 7), peak("sliced", 7)),
'</section><footer>R 4.6.2 and mgcv 1.9-5 on macOS. These comparisons describe one simulation. Only the 30-category data were fitted to convergence.</footer></body></html>'
), args[2L], useBytes = TRUE)
