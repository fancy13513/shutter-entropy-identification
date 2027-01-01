import typst,subprocess
from pathlib import Path
for f in Path('.').glob('Shutter-*.md'):
    src=subprocess.check_output(['pandoc',str(f),'-t','typst']).decode()
    header="""#set page(paper:"a4",margin:20mm,numbering:"1")
#set text(font:("Libertinus Serif","Noto Serif CJK SC"),size:11pt)
#set heading(numbering:none)
#show heading: set text(fill:rgb("#086767"))
#set par(leading:0.72em)
"""
    t=f.with_suffix('.typ')
    t.write_text(header+src)
    typst.compile(str(t),output=str(f.with_suffix('.pdf')))
