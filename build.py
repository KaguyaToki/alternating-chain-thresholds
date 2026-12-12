from pathlib import Path
ROOT = Path(__file__).resolve().parent
import io,typst
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from pypdf import PdfReader,PdfWriter
try:
    doc,warnings=typst.compile_with_warnings(str(ROOT / 'note.typ'))
    for warn in warnings[:6]: print(warn.diagnostic)
except typst.TypstError as e:
    print(e.diagnostic)
    raise
pdf=PdfReader(io.BytesIO(doc))
writer=PdfWriter()
for i,pg in enumerate(pdf.pages,1):
    w,h=float(pg.mediabox.width),float(pg.mediabox.height)
    b=io.BytesIO()
    c=canvas.Canvas(b,pagesize=(w,h))
    c.setFillColor(HexColor('#006c69'))
    c.setFont("Helvetica-Bold",8.4)
    c.drawString(62,h-37,"MATHEMATICAL PHYSICS     /     ALTERNATING CHAINS")
    c.setFont('Helvetica',8.4)
    c.drawRightString(w-62,h-37,"RESEARCH NOTE     ·     12 DEC 2026")
    c.setStrokeColor(HexColor('#a4bfbd'))
    c.setLineWidth(.55)
    c.line(62,h-45,w-62,h-45)
    c.line(62,46,w-62,46)
    c.setFillColor(HexColor('#476070'))
    c.drawString(62,31,"CODEX     /     WORKING DRAFT                                     NOT PEER REVIEWED")
    c.drawRightString(w-62,31,"%02d     /     %02d"%(i,len(pdf.pages)))
    c.save()
    pg=writer.add_page(pg)
    pg.merge_page(PdfReader(io.BytesIO(b.getvalue())).pages[0])

    st=pg.extract_text()
    print('Page', i, 'text length', len(st))
writer.add_metadata({'/Title':'交替离子链的临界密度与周期长度','/Author':'Codex (OpenAI AI model)'})
writer.write(str(ROOT / 'alternating-chains.pdf'))
