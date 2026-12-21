# Render the archived results from the repository root using base R.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
read <- function(name) read.csv(file.path(args[1L], paste0(name, ".csv")))
large <- read("large")
small <- read("fits")
cv <- read("cv")
reml <- read("reml")
wide <- read("wide")
profile <- read("profile")
proto <- read.csv("tools/benchmark-mln/stage8b/results/large.csv")
stopifnot(identical(large$rule, c("product7", "nested4")),
          identical(large$rule, proto$rule), nrow(small) == 16L)

tab <- function(headings, rows)
  c('<div class="wrap"><table><thead><tr>', sprintf("<th>%s</th>", headings),
    "</tr></thead><tbody>", rows, "</tbody></table></div>")
bar <- function(values, unit) {
  sprintf('<td style="--width:%.2f%%"><span>%.2f %s</span></td>',
          100 * values / max(values), values, unit)
}
flag <- function(key) ifelse(key == "nested4", ' class="focus"', "")
labels <- c("Product 7", "Nested 4", "Nested 5")
methods <- c("REML", "NCV", "QNCV")
panel <- function(i) {
  d <- if (i == 1L) reml else cv[cv$method == tolower(methods[i]), ]
  err <- if (i == 1L) d$max_d1H else d$max_gradient
  stopifnot(identical(d$rule, c("product", "nested4", "nested5")))
  c(sprintf('<div class="panel" id="p%d">', i),
    tab(c("Rule", "Elapsed time", "Peak RSS", if (i == 1L) "Trace change" else "Gradient change"),
        sprintf('<tr%s><th>%s</th>%s%s<td>%s</td></tr>', flag(d$rule), labels,
                bar(d$elapsed, "s"), bar(d$peak_mib, "MiB"),
                ifelse(err == 0, "Reference", sprintf("%.2e", err)))),
    if (i == 1L) "<p>Maximum absolute change in the contracted third derivatives used by the REML gradient.</p>"
    else sprintf("<p>Maximum absolute change in the gradient across 29 smoothing parameters. The nested level 4 criterion changed by %.2e over 35 neighbourhoods.</p>", d$max_score[2]),
    "</div>")
}
keys <- c("product", "stage8b", "nested4")
fit_time <- c(large$seconds[1], proto$seconds[2], large$seconds[2])
fit_peak <- c(large$peak_mib[1], proto$peak_mib[2], large$peak_mib[2])
small <- small[small$rule %in% c("nested4", "nested5"), ]
writeLines(c(
'<!doctype html><html lang="en"><head><meta charset="utf-8">',
'<meta name="viewport" content="width=device-width, initial-scale=1">',
'<title>Stage 8c · Three-factor integration</title>',
'<style>
*{box-sizing:border-box}body{max-width:950px;margin:auto;padding:30px 16px 48px;background:#f4f4ef;color:#183748;font:15px/1.53 system-ui,sans-serif}
h1,h2{font:400 clamp(30px,5vw,43px)/1.12 Georgia,serif;margin:8px 0 12px}h2{font-size:27px}
section{padding:clamp(16px,3vw,26px);background:white;border:1px solid #d5dddd;border-radius:12px;margin:16px 0}
p,footer{margin:8px 0 13px;color:#405966}small,footer{font-size:13px}b,.focus{color:#006963;font-weight:650}
.wrap{overflow:auto}table{width:100%;border-collapse:collapse;white-space:nowrap;font-variant-numeric:tabular-nums}
th,td{text-align:right;border-top:1px solid #dce4e5;padding:9px 10px}th:first-child{text-align:left}
thead th{border:0;font-size:13px}tbody th{font-weight:550}td[style]{min-width:132px;background:linear-gradient(to right,#edf1f3 var(--width),transparent var(--width))}
.focus td[style]{background:linear-gradient(to right,#d4eee7 var(--width),transparent var(--width))}
input{position:absolute;opacity:0}label{cursor:pointer;display:inline-block;padding:6px 12px;border:1px solid #94aaaa;border-radius:6px;margin:3px 4px 8px 0}
input:checked+label{background:#193e4c;color:white}input:focus-visible+label{outline:2px solid #b25627}
.panel{display:none}.panel p{font-size:14px}code{color:#006963}',
sprintf("#m%d:checked~#p%d{display:block}", 1:3, 1:3),
'</style></head><body>',
'<b>INLAWS &nbsp; / &nbsp; STAGE 8c</b><h1>Three residual factors on a nested grid</h1>',
'<p>For three factors, <code>sparse_level = 4</code> uses 297 points and <code>sparse_level = 5</code> uses 513. The default product rule used 343 points in this 30-category example.</p>',
'<section><h2>Complete 30-category EFS fit</h2>',
'<p>105 synthetic samples, 29 separate smooths, one independent logit SD and 84 loading intercepts. Each fit used four threads.</p>',
tab(c("Integration", "Elapsed time", "Peak resident memory"),
    sprintf('<tr%s><th>%s</th>%s%s</tr>', flag(keys),
            c("Product 7", "Nested 4 · prototype", "Nested 4 · package"),
            bar(fit_time, "s"), bar(fit_peak, "MiB"))),
sprintf('<p>Compared with the product fit, the largest relative change in smoothing parameters was <b>%.6f%%</b>. The relative change in log-ratio covariance was <b>%.6f%%</b>.</p>',
        100 * large$max_relative_sp[2], 100 * large$relative_cov[2]),
sprintf('<p><small>The largest allocation when shifting logits for the likelihood fell from %.2f to %.2f MiB. Peak resident memory covers the entire process and varies with the allocator.</small></p></section>',
        profile$old_shift_mib[1], profile$new_shift_mib[1]),
'<section><h2>One evaluation at the fitted coefficients</h2>',
'<p>Choose the smoothness criterion. Each run used two threads and the same penalised system. NCV and QNCV delete three whole compositions together and reverse the prediction order within each group.</p>',
sprintf('<input type="radio" name="method" id="m%d" %s><label for="m%d">%s</label>',
        1:3, c("", "checked", ""), 1:3, methods),
unlist(lapply(1:3, panel)),
'</section><section><h2>Complete six-category fits</h2>',
'<p>Each row gives a separate fit to 48 samples, compared with the same method using 11 points per axis. The smoothing and covariance columns show relative changes. The last column gives the largest absolute difference in log mass when rescoring with the finer rule.</p>',
tab(c("Method", "Level", "Smoothing", "Covariance", "Log mass"),
    sprintf('<tr%s><th>%s</th><td>%s</td><td>%+.5g%%</td><td>%.5g%%</td><td>%.2e</td></tr>',
            flag(small$rule), ifelse(small$method == "efs", "REML · EFS", small$method),
            sub("nested", "", small$rule), 100 * small$relative_sp, 100 * small$relative_cov,
            small$max_abs_logmass)),
'</section><section><h2>Memory at 70 categories</h2>',
'<p>One sample evaluated through third order, with two threads. The last two rows compare identical level 5 grids.</p>',
tab(c("Rule", "Elapsed time", "Peak resident memory"),
    sprintf('<tr><th>%s</th>%s%s</tr>',
            c("Product 7", "Nested 4", "Nested 5 · slices", "Nested 5 · whole"),
            bar(wide$elapsed, "s"), bar(wide$peak_mib, "MiB"))),
sprintf('<p>Largest absolute difference after slicing <b>%.2e</b>.</p>', max(unlist(read("slicing")))),
'</section><footer>Single runs on arm64 macOS. Some runs overlapped with other checks. These timings describe the tested examples and can vary across runs. All data are synthetic.</footer></body></html>'
), args[2L], useBytes = TRUE)
