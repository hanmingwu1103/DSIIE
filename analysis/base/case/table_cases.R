# Optional stand-alone TeX fragments. Only standard LaTeX commands are used.
s <- read.csv("sensitivity_summary.csv")
a <- c("\\begin{table}[!htbp]","\\centering\\small",
  "\\caption{Nested sensitivity analyses. Each entry is the mean NRMSE over ten repetitions of ten-fold validation. The resolutions are five slices for SIIE(5), ten for SIIE(10), and five slices with two cells each for DSIIE.}",
  "\\label{tab:sjs-case-perturbations}","\\setlength{\\tabcolsep}{3.2pt}",
  "\\begin{tabular}{@{}llrrrrrr@{}}","\\hline",
  " & & \\multicolumn{3}{c}{Primary grid} & \\multicolumn{3}{c}{Wider grid} \\\\",
  "\\cline{3-5}\\cline{6-8}",
  "Data & Rule & SIIE(5) & SIIE(10) & DSIIE & SIIE(5) & SIIE(10) & DSIIE \\\\",
  "\\hline")
nm <- c(RD16="Real estate",RD06="Plasma",Mussels="Mussels",RD14="Yacht")
for(id in names(nm)) {
  u <- s[s$id==id,]
  for(i in sort(unique(u$variant))) {
    z <- u[u$variant==i,]; z <- z[match(c("SIIE","fine","DSIIE"),z$method),]
    stopifnot(nrow(z)==3L,!anyNA(z))
    a <- c(a,paste0(if(i==0) nm[id] else ""," & ",
              if(i==0)"Original" else if(id=="RD14") paste0("$",i,"^\\circ$") else paste("Key",i),
              " & ",paste(sprintf("%.5f",c(z$primary,z$wide)),collapse=" & ")," \\\\"))
  }
  a <- c(a,"\\hline")
}
a <- c(a,"\\end{tabular}","\\par\\smallskip",
"\\begin{minipage}{0.98\\linewidth}\\footnotesize",
"For real estate, plasma and mussels the original ordering resolves tied responses by observation ID. Each alternative uses a random key attached to each ID and held fixed across methods and folds. For yacht the ordering is fixed. Each angle rotates adjacent axes in every flagged positive eigenspace of a cell covariance, in order of decreasing eigenvalues. Only SIIE(5) had flagged pairs. The outer and inner folds were held fixed. Each rule was applied before tuning and again at refitting. These checks are descriptive.",
"\\end{minipage}","\\end{table}")
writeLines(a,"tab_case_sensitivity.tex")
d <- read.csv("tie_summary.csv")
d <- d[d$method=="DSIIE",]
nm <- c(RD01="Ozone",RD02="AIS",RD06="Plasma",RD07="Automobiles",RD08="Prostate",RD09="Body fat",
 RD10="Biomass",RD11="Concrete strength",RD13="Airfoil",RD14="Yacht",RD15="Aquatic toxicity",RD16="Real estate",
 RD17="Concrete slump",RD19="Fish toxicity",RD20="Computer hardware",Mussels="Mussels",Hitters="Baseball salaries",College="College")
stopifnot(nrow(d)==length(nm),setequal(names(nm),d$id))
d <- d[match(names(nm),d$id),]
a <- c("\\begin{table}[!htbp]","\\centering\\small",
  "\\caption{DSIIE sensitivity to ordering within tied responses on the full data. Each analysis uses five primary slices and two cells per slice.}",
  "\\label{tab:sjs-case-keys}","\\begin{tabular}{@{}lrrrr@{}}","\\hline",
  "Data & Split boundaries & Rows in split groups & Median & Maximum \\\\","\\hline",
  sprintf("%s & %d & %d & %.4f & %.4f \\\\",nm,d$cuts,d$affected,d$median,d$max),
  "\\hline","\\end{tabular}","\\par\\smallskip",
  "\\begin{minipage}{0.98\\linewidth}\\footnotesize",
  "The second column counts boundaries that separate identical responses. The third counts the distinct observations in these groups. The final two columns summarize the spectral norm of the change in the two-dimensional projector for standardized predictors across 20 random tie keys, relative to the original ordering. A value near one indicates a large change in at least one direction. Reordering rows with the keys held fixed, then restoring the original IDs before estimation, left all projectors unchanged.",
  "\\end{minipage}","\\end{table}")
writeLines(a,"tab_case_keys.tex")

