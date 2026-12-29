set -eu
cd "$(dirname "$0")"
mkdir -p build
cat >build/preamble.tex <<'TEX'
\documentclass[11pt]{article}
\usepackage[margin=.88in,headheight=15pt]{geometry}
\usepackage[T1]{fontenc}
\usepackage{amsmath,amssymb,newtxtext,newtxmath,microtype,graphicx,float,booktabs,longtable,array,xcolor,fancyhdr,titlesec}
\definecolor{ink}{HTML}{173048}
\definecolor{sea}{HTML}{006059}
\usepackage[colorlinks=true,urlcolor=sea,linkcolor=sea,pdftitle={Twenty instruments are necessary for spherical timing},pdfauthor={Xinglang Zhang and Zhiqing Cui}]{hyperref}
\hypersetup{bookmarksdepth=1}
\renewcommand{\familydefault}{\rmdefault}
\renewcommand{\sfdefault}{cmss}
\setlength{\parindent}{0pt}
\setlength{\parskip}{.36em}
\setcounter{secnumdepth}{-1}
\titleformat{\section}{\color{ink}\huge\bfseries}{}{0pt}{}
\titleformat{\subsection}{\color{ink}\LARGE\bfseries}{}{0pt}{}
\titleformat{\subsubsection}{\color{sea}\large\bfseries}{}{0pt}{}
\pagestyle{fancy}\fancyhf{}
\fancyhead[L]{\small\sffamily\color{sea}Spherical arrays \quad / \quad Timing response}
\fancyhead[R]{\small\sffamily\color{ink}Zhang and Cui \quad / \quad 29 December 2026}
\fancyfoot[R]{\sffamily\thepage}
\newcommand{\tightlist}{\setlength{\itemsep}{0pt}}
\renewcommand{\labelitemi}{$\bullet$}
\raggedbottom
\newcommand{\pandocbounded}[1]{\resizebox{\linewidth}{!}{#1}}
\begin{document}
TEX
pandoc -f markdown+tex_math_dollars -t latex proof.md >build/body.tex
cat build/preamble.tex build/body.tex >build/paper.tex
printf "%s\n" '\end{document}' >>build/paper.tex
(cd build && latexmk -pdf -interaction=nonstopmode -halt-on-error paper.tex >run.log)
cp build/paper.pdf proof.pdf
pdftotext -layout proof.pdf build/plain.txt
python3 - <<'PY'
from pathlib import Path
for i,p in enumerate(Path('build/plain.txt').read_text().split('\f')):
 a=[l.strip() for l in p.splitlines() if l.strip()]
 if a:print(i+1,len(a),'  '.join(a[1:3])[:100],a[-2][:70])
PY
