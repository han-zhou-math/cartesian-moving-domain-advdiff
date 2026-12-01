"""Assemble the generated PDF panels in the order of revision Figures 2–7."""
from pathlib import Path
import shutil
import subprocess
import tempfile

root = Path(__file__).resolve().parent
out = root/"figures"
out.mkdir(exist_ok=True)
groups = {
    2: ("manufactured", ["circle_snapshots"]),
    3: ("manufactured", ["circle_error", "circle_gmres"]),
    4: ("manufactured", ["star_snapshots"]),
    5: ("manufactured", ["star_error", "star_gmres"]),
    6: ("coupled", ["coupled_snapshots"]),
    7: ("coupled", ["coupled_gmres", "coupled_mass_defect", "coupled_mass_accumulated"]),
}
for number, (section, panels) in groups.items():
    files = [root/section/"figures"/(name+".pdf") for name in panels]
    dest = out/f"Figure_{number}.pdf"
    if len(files)==1:
        shutil.copyfile(files[0], dest)
        continue
    with tempfile.TemporaryDirectory() as temporary:
        stage = Path(temporary)
        for i, path in enumerate(files):
            shutil.copyfile(path, stage/f"panel{i}.pdf")
        graphics = r"\hskip 4pt ".join(
            rf"\includegraphics[height=170pt]{{panel{i}.pdf}}" for i in range(len(files)))
        tex = (r"\documentclass{article}\usepackage{graphicx}\pagestyle{empty}"
               r"\begin{document}\setbox0=\hbox{"+graphics+r"}"
               r"\pdfpagewidth=\wd0\pdfpageheight=\ht0"
               r"\pdfhorigin=0pt\pdfvorigin=0pt\shipout\box0\end{document}")
        (stage/"figure.tex").write_text(tex)
        subprocess.run(["pdflatex","-halt-on-error","-interaction=batchmode","figure.tex"],
                       cwd=stage,check=True)
        shutil.copyfile(stage/"figure.pdf", dest)
    print(dest)
