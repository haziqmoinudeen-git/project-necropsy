"""Original vector mark and SVG/PNG release identity."""
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

ROOT=Path(__file__).resolve().parents[2]/"branding"
BONE="#f6f3ed"
INK="#242930"
TEAL="#6ab2a8"
RED="#cd6874"


def mark(line, teal=TEAL, crimson=RED):
    return f'''
<g fill="none" stroke="{line}" stroke-width="3">
<path d="M64 12C38 12 15 32 15 60s19 48 49 48 49-22 49-50c0-27-22-46-49-46Z"/>
<path d="M64 23C43 23 27 39 27 60s16 37 37 37 37-16 37-37-16-37-37-37Z" opacity=".5"/>
<path d="M36 50h18l15 15h22M39 72h13l16-35h20" stroke="{teal}" stroke-linecap="round"/>
<path d="M70 6v109" stroke="{crimson}" stroke-width="1.8" stroke-dasharray="3 4"/>
<circle cx="55" cy="50" r="4" fill="{line}"/><circle cx="88" cy="65" r="4" fill="{line}"/>
<path d="M97 101l14 14m-79-94L19 8" opacity=".45"/>
</g>'''


def svg(name, w, h, body):
    (ROOT/name).write_text(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" role="img">{body}</svg>\n')


for name,line in [("logo.svg",INK),("logo-light.svg",INK),("logo-dark.svg",BONE)]:
    svg(name,128,125,mark(line))
svg("wordmark.svg",630,126,mark(INK)+
    f'<text x="145" y="74" font-family="DejaVu Sans, sans-serif" font-size="35" font-weight="700" fill="{INK}">PROJECT NECROPSY</text>')
svg("readme-banner.svg",1160,245,
    f'<rect width="1160" height="245" rx="12" fill="{INK}"/>'
    +'<g transform="translate(46 50) scale(1.25)">'+mark(BONE)+"</g>"
    +f'<g fill="{BONE}" font-family="DejaVu Sans, sans-serif">'
    +'<text x="242" y="104" font-size="47" font-weight="700" letter-spacing="2">PROJECT NECROPSY</text>'
    +'<text x="245" y="150" font-size="21">A computational forensic audit of LUCA’s ancestral genome,</text>'
    +'<text x="245" y="185" font-size="21">physiological architecture and ecological reconstruction.</text></g>'
    +f'<path d="M245 202h657" stroke="{RED}" stroke-width="2"/>')

image=Image.new("RGB",(1280,640),INK)
draw=ImageDraw.Draw(image)
from matplotlib import font_manager
font_path=font_manager.findfont("DejaVu Sans")
bold_path=font_manager.findfont(font_manager.FontProperties(family="DejaVu Sans",weight="bold"))
for size,width,col in [(288,4,BONE),(249,2,"#a1a5a2"),(208,2,"#656d73")]:
    x,y=94+(288-size)//2,169+(288-size)//2
    draw.ellipse((x,y,x+size,y+size),width=width,outline=col)
draw.line([(150,278),(211,278),(250,330),(325,330)],fill=TEAL,width=7)
draw.line([(159,335),(201,335),(247,216),(313,216)],fill=TEAL,width=7)
for y in range(151,474,14):
    draw.line((249,y,249,y+7),fill=RED,width=3)
draw.text((428,224),"PROJECT NECROPSY",font=ImageFont.truetype(bold_path,58),fill=BONE)
draw.text((432,320),"A computational forensic audit of LUCA",font=ImageFont.truetype(font_path,30),fill=BONE)
draw.text((432,371),"Genome  ·  Physiology  ·  Ecology",font=ImageFont.truetype(font_path,26),fill=TEAL)
draw.line((432,424,1154,424),fill=RED,width=3)
image.save(ROOT/"social-preview.png")
