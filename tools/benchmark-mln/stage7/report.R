# Rscript --vanilla tools/benchmark-mln/stage7/report.R RESULTS_DIR OUTPUT.html
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
read <- function(file) read.csv(file.path(args[1L], paste0(file, ".csv")))
fits <- read("fits-comparison")
ev <- read("summary")
errors <- read("agreement")
fe <- read("fits-agreement")
stopifnot(nrow(fits) == 3L, all(fits$threads == 4L), nrow(ev) == 16L,
          all(ev$repetitions == 3L), nrow(errors) == 300L, nrow(fe) == 57L,
          all(errors$exact), all(fe$exact))

# Show all settings for each problem on the same within-row scale.
table_html <- function(data, metric, full) {
  four <- subset(data, threads == 4L)
  four <- four[order(sub("-[a-z]+$", "", four$case), !endsWith(four$case, "reml"),
                     four$case), ]
  values <- cbind(four[[paste0(metric, "_1")]], four[[metric]])
  if (!full) {
    two <- subset(data, threads == 2L)
    values <- cbind(values[, 1L], two[[metric]][match(four$case, two$case)], values[, 2L])
  }
  stopifnot(all(is.finite(values)), all(values > 0))
  memory <- metric == "peak_MiB"
  time <- metric == "elapsed"
  row <- function(i) {
    key <- strsplit(four$case[i], "-", fixed = TRUE)[[1L]]
    rank <- sub("mln", "", key[3L])
    title <- paste(rank, if (rank == "1") "factor" else "factors")
    detail <- if (full) paste(four$iter[i], "outer iterations") else
      paste(toupper(key[4L]), "&#183;", key[1L], "categories")
    x <- values[i, ]
    bars <- sprintf('<i style="width:%.3f%%"></i>', 100 * x / max(x))
    change <- if (time) sprintf("%.2f&#215;", x[1L] / tail(x, 1L)) else
      sprintf("%+.1f%%", 100 * (tail(x, 1L) / x[1L] - 1))
    cells <- sprintf("<td>%s</td>", sprintf(if (memory) "%.1f" else "%.3f", x))
    paste0("<tr><th scope='row'>", title, "<small>", detail,
           "</small></th><td class='chart'>", paste(bars, collapse = ""), "</td>",
           paste(cells, collapse = ""), "<td><b>", change, "</b></td></tr>")
  }
  paste0("<div class='scroll'><table><thead><tr><th>Model</th><th>",
         if (memory) "MiB" else "Seconds", "</th><th>1 thread</th>",
         if (!full) "<th>2 threads</th>", "<th>4 threads</th><th>",
         if (time) "Speedup" else "Change", "</th></tr></thead><tbody>",
         paste(vapply(seq_len(nrow(four)), row, ""), collapse = "\n"),
         "</tbody></table></div>")
}
panel <- function(metric) {
  paste0('<div class="panel" id="p-', metric, '">',
         '<section><h2>Complete REML fits</h2>',
         '<p>30 categories, 105 samples and 29 smoothing parameters. One fit per setting with outer BFGS.</p>',
         table_html(fits, metric, TRUE), '</section>',
         '<section><h2>One gradient evaluation</h2>',
         '<p>Medians of three runs at fixed coefficients. The 70-category models use 180 samples. ',
         'NCV and QNCV use all 35 neighbourhoods of three samples each.</p>',
         table_html(ev, metric, FALSE), '</section></div>')
}
writeLines(c(
'<!doctype html><html lang="en"><head><meta charset="utf-8">',
'<meta name="viewport" content="width=device-width, initial-scale=1">',
'<title>OpenMP scaling for multinomial logistic-normal GAMs</title>',
'<style>
*{box-sizing:border-box}body{margin:0 auto;padding:24px 12px;max-width:980px;background:#f4f4ef;color:#143245;font:15px/1.5 system-ui,sans-serif}
h1,h2{font:400 clamp(29px,4vw,43px)/1.15 Georgia,serif;margin:10px 0}h2{font-size:26px}
p,small,footer{color:#48616b}p{margin:5px 0 16px}small{display:block;font-weight:400}
section,details{margin:18px 0;padding:clamp(14px,3vw,26px);border:1px solid #d5dddd;background:white;border-radius:12px}
.scroll{overflow:auto}table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums;white-space:nowrap}
th,td{text-align:right;border-top:1px solid #dce4e5;padding:11px 8px}th{text-align:left;font-weight:550}
thead th{text-align:right;border:0;font-size:13px}thead th:first-child{text-align:left}
.chart{width:28%;min-width:100px}i{display:block;height:7px;margin:4px 0;background:#8799b2;border-radius:2px}
i:nth-child(2){background:#cf8731}i:last-child{background:#007369}b,summary{color:#006963;font-weight:650}
summary,label{cursor:pointer}label{display:inline-block;margin:4px 4px 4px 0;border-radius:6px;border:1px solid #aebebe;padding:8px 12px}
input{position:absolute;opacity:0}input:checked+label{background:#163d4b;color:white}input:focus-visible+label{outline:3px solid #cf8731}
.panel{display:none}#elapsed:checked~#p-elapsed,#cpu:checked~#p-cpu,#peak_MiB:checked~#p-peak_MiB{display:block}
footer,details{font-size:14px}code{font-size:14px}details p{margin:12px 0 0}
</style></head><body>',
'<b>INLAWS &nbsp; / &nbsp; STAGE 7</b><h1>OpenMP and multinomial logistic-normal GAMs</h1>',
'<p>Use <code>control = mgcv::gam.control(nthreads = 4, ncv.threads = 4)</code> in <code>gam()</code>. ',
'The first setting controls ordinary fitting. The second controls the extra integration for neighbourhood cross-validation.</p>',
'<input type="radio" name="metric" id="elapsed" checked><label for="elapsed">Elapsed time</label>',
'<input type="radio" name="metric" id="cpu"><label for="cpu">CPU time</label>',
'<input type="radio" name="metric" id="peak_MiB"><label for="peak_MiB">Peak memory</label>',
'<p><small>Bars follow column order and share a scale within each row. Changes compare four threads with one.</small></p>',
vapply(c("elapsed", "cpu", "peak_MiB"), panel, ""),
'<details><summary>All 357 numerical comparisons matched exactly</summary>',
'<p>The three full-fit pairs matched across 19 components each, including coefficients, smoothing parameters, ',
'predicted proportions and covariance matrices. The other 300 comparisons cover derivatives, scores, ',
'held-out predictions and related quantities at fixed coefficients. These checks isolate the effect of threading.</p></details>',
'<footer>Timings are from the initial OpenMP benchmark. We also verified the results after routing thread settings through <code>gam.control()</code>. ',
'Apple silicon, macOS, R 4.6.2 and mgcv 1.9-5. Peak resident memory covers the whole worker process. ',
'Some timings overlapped with package checks. The deletion solves remain serial.</footer></body></html>'
), args[2L], useBytes = TRUE)
