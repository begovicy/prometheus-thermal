"""Reproduce scientific demonstration media from bundled synthetic model inputs."""
from pathlib import Path
import sys, tempfile, subprocess, math
from PIL import Image, ImageDraw, ImageFont
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
OUT=ROOT/"docs"
def font(n,bold=False):
    for p in (Path("C:/Windows/Fonts/"+("segoeuib.ttf" if bold else "segoeui.ttf")),Path("/usr/share/fonts/truetype/dejavu/"+("DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"))):
        if p.exists():return ImageFont.truetype(str(p),n)
    return ImageFont.load_default()
def canvas(title,subtitle,footer):
    im=Image.new("RGB",(1440,900),"#101c25");d=ImageDraw.Draw(im)
    def text(x,y,s,n=23,c="#dce9ed",bold=False):
        d.text((x,y),str(s),font=font(n,bold),fill=c)
    d.rectangle((0,0,1440,8),fill="#60d1b6")
    text(40,30,"BEGOVIC / NUMERICAL EXPERIMENT",19,"#80a9b2",True)
    text(40,70,title,43,bold=True)
    text(42,135,subtitle,22,"#a7bcc6")
    text(42,852,footer,18,"#a7bcc6")
    return im,d,text
def axes(d,text,rect,xlim,ylim,xlabel,ylabel):
    l,t,r,b=rect
    d.rounded_rectangle((l-72,t-56,r+25,b+66),12,fill="#192d38",outline="#3c5662")
    text(l-56,t-42,ylabel,20,"#aac5cb",True)
    def xy(x,y):
        return (l+(r-l)*(x-xlim[0])/(xlim[1]-xlim[0]), b-(b-t)*(y-ylim[0])/(ylim[1]-ylim[0]))
    for i in range(5):
        v=ylim[0]+(ylim[1]-ylim[0])*i/4
        _,y=xy(xlim[0],v);d.line((l,y,r,y),fill="#304854",width=1)
        text(l-65,y-11,f"{v:.3g}",17,"#aac5cb")
        v=xlim[0]+(xlim[1]-xlim[0])*i/4
        x,_=xy(v,ylim[0]);text(x-12,b+8,f"{v:.3g}",17,"#aac5cb")
    text((l+r)//2-65,b+36,xlabel,17,"#aac5cb")
    return xy
def line(d,xy,points,color,width=4):
    points=[xy(x,y) for x,y in points]
    if len(points)>1:d.line(points,fill=color,width=width)
def card(d,text,x,y,label,value,width=306):
    d.rounded_rectangle((x,y,x+width,y+92),10,fill="#1a303b",outline="#3c5662")
    text(x+16,y+12,label,18,"#aac5cb")
    text(x+16,y+43,value,27,"#eaf5f4",True)
def media(images,stem):
    OUT.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory() as td:
        td=Path(td);count=0
        for im in images:
            for _ in range(12):
                im.save(td/f"{count:04d}.png");count+=1
        images[-1].save(OUT/(stem+".png"))
        cmd=["ffmpeg","-hide_banner","-loglevel","error","-y","-framerate","8","-i",str(td/"%04d.png")]
        subprocess.run(cmd+["-vf","scale=1200:-2","-c:v","libx264","-crf","20","-pix_fmt","yuv420p","-movflags","+faststart",str(OUT/(stem+".mp4"))],check=True)
        subprocess.run(cmd+["-filter_complex","scale=1000:-2,split[a][b];[a]palettegen=max_colors=128[p];[b][p]paletteuse=dither=bayer","-loop","0",str(OUT/(stem+".gif"))],check=True)
        print("Generated",count,"frames from computed model results.")

def main():
    import json
    from thermal import ThermalModel,Layer,Boundary
    cfg=json.loads((ROOT/"examples/layered.json").read_text(encoding="utf-8"))
    model=ThermalModel([Layer(**x) for x in cfg["layers"]],Boundary(**cfg["left"]),Boundary(**cfg["right"]))
    r=model.refine_time(cfg["duration"],cfg["steps"],cfg["method"])
    images=[];colors=["#9bb9cf","#f4b876","#62d3b7"]
    vals=[v for run in r["runs"] for v in run["temperature_K"]]
    lo,hi=min(vals),max(vals);pad=max(1,(hi-lo)*.06)
    all_flux=[v for run in r["runs"] for v in run["flux_profile"]["face_flux_W_m2"]]
    low=min(0,*all_flux);high=max(0,*all_flux);margin=max(1,(high-low)*.05)
    for i,run in enumerate(r["runs"]):
        im,d,tx=canvas("Thermal refinement laboratory","Fixed spatial mesh / final temperature and signed rightward heat flux","Illustrative constant-property layers; self-convergence is not a certified absolute error bound.")
        xy=axes(d,tx,(114,260,640,570),(0,sum(model.width)),(lo-pad,hi+pad),"Position (m)","Temperature (K)")
        for j in range(i+1):
            line(d,xy,zip(model.x,r["runs"][j]["temperature_K"]),colors[j])
        flux=run["flux_profile"];f=flux["face_flux_W_m2"]
        xy2=axes(d,tx,(800,260,1380,570),(0,sum(model.width)),(low-margin,high+margin),"Position (m)","Rightward flux (W/m2)")
        line(d,xy2,zip(flux["face_positions_m"],f),colors[i])
        tx(110,174,"Final profiles / same mesh",21,bold=True)
        tx(800,174,f"Current resolution: {run['steps']} steps",21,colors[i],True)
        for j in range(i+1):tx(110+170*j,650,f"{r['runs'][j]['steps']} steps",19,colors[j],True)
        card(d,tx,40,700,"Current steps",run["steps"],320)
        card(d,tx,385,700,"Coarse to medium",f"{r['coarse_to_medium_max_K']:.5g} K" if i>=1 else "Pending",320)
        card(d,tx,730,700,"Medium to fine",f"{r['medium_to_fine_max_K']:.5g} K" if i>=2 else "Pending",320)
        order=r["observed_order"]
        card(d,tx,1075,700,"Observed order",("N/A" if order is None else f"{order:.3f}") if i==2 else "Pending",325)
        images.append(im)
    media(images,"thermal-refinement")
if __name__=="__main__":main()
