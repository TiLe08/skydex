"""Display central 15 arcsec of normalized DECam stacks, east right."""
import numpy as np
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from io import BytesIO
from PIL import Image
import csv
def plot(folder,output):
    with open(Path(__file__).with_name('scores.csv')) as f:
        rows=list(csv.DictReader(f))
    fig,axs=plt.subplots(4,4,figsize=(8,8.5),facecolor='#0e1b2b')
    fig.subplots_adjust(left=.165,right=.975,bottom=.083,top=.845,hspace=.06,wspace=.04)
    def label(x,y,s,size=11,c='white',ha='left',bold=False):
        fig.text(x,y,s,ha=ha,va='center',color=c,fontsize=size,weight='bold' if bold else 'normal')
    label(.04,.952,'2025 NJ192   /   Four nights with DECam',18,bold=True)
    label(.04,.91,'2019 observing nights at Cerro Tololo     •     71 exposures in g, i and z',11,'#b5ccde')
    for j,title in enumerate(['First half','Second half','Full night','Reversed']):
        label(.265+j*.204,.866,title,11,'#99e3d6' if j<3 else '#ffc783','center',True)
    for i,r in enumerate(rows[::3]):
        date=r['date']
        y=.752-i*.194
        label(.144,y+.016,('Aug ' if i<2 else 'Sep ')+date[-2:],12,'white','right',True)
        label(.144,y-.017,r['count']+' frames',9,'#b5ccde','right')
        for j,(part,key) in enumerate([('early','real'),('late','real'),('full','real'),('full','reverse')]):
            z=np.load(folder/('nj-'+date+part+'.npz'))[key][20:77,20:77]
            ax=axs[i,j]
            ax.imshow(z,cmap='magma',vmin=-2,vmax=9,origin='lower',interpolation='bilinear')
            ax.axis('off')
            for x1,x2 in [(15,20),(36,41)]:
                ax.plot([x1,x2],[28]*2,color='#79ffee',lw=1)
    label(.04,.042,'15″ per panel    •    North up, east right    •    Same intensity scale throughout',10,'#b5ccde')
    b=BytesIO()
    fig.savefig(b,dpi=130,format='png')
    Image.open(b).convert('RGB').save(output,quality=85,method=6)
if __name__=='__main__':
    plot(Path.cwd(),Path('stacks.webp'))
