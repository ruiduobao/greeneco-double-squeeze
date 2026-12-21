"""Draw from archived results and the authorised NC display layer. Use -I and enable assertions."""
import os
import sys
from pathlib import Path
import argparse
sys.path.insert(0,str(Path(__file__).resolve().parent))
import cartography as carto


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('data','out','private','qa'):
        parser.add_argument('--'+name,type=Path,required=name in ('data','out'))
    parser.add_argument('--fig',nargs='+',help='Figure IDs such as 1 4 S2 S9')
    parser.add_argument('--boundary',type=Path,help='Authorised NC display shapefile with its four sidecars')
    parser.add_argument('--statistical-geometry',type=Path,help='Original Natural Earth cache for the three statistical masks')
    opt=parser.parse_args()
    if not __debug__:parser.error('Boundary checks require enabled assertions')
    if opt.boundary:os.environ['GREEN_ECO_DISPLAY_BOUNDARY']=str(opt.boundary.resolve())
    if opt.statistical_geometry:os.environ['GREEN_ECO_STATISTICAL_GEOMETRY']=str(opt.statistical_geometry.resolve())
    carto.boundary(opt.data)
    carto.footprints(opt.data)
    names=opt.fig or ['1','2','3','4']+['S'+str(i) for i in range(1,10) if i!=2 or opt.private]
    for name in names:
        if name in ('1','2','3','4'):import main_figures as module
        elif name in ('S1','S2','S3','S4','S5'):import supplement_a as module
        elif name in ('S6','S7','S8','S9'):import supplement_b as module
        else:parser.error('Invalid figure '+name)
        if name=='S2' and not opt.private:parser.error('Authorised facility input required for S2')
        plate=getattr(module,'fig'+name)(opt)
        plate.finish(opt)


if __name__=='__main__':main()
