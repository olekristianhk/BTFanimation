import sys, json, osmium, shapely, shapely.wkb
from shapely.geometry import LineString, Point
from shapely.prepared import prep
from collections import defaultdict
src, outdir = sys.argv[1], sys.argv[2]
wkb = osmium.geom.WKBFactory()
HW = set('motorway trunk primary secondary tertiary unclassified residential living_street pedestrian service road motorway_link trunk_link primary_link secondary_link tertiary_link'.split())
PATH = set('footway path cycleway steps bridleway pedestrian living_street residential unclassified'.split())
RAIL = set('rail subway light_rail tram'.split())

class Areas(osmium.SimpleHandler):
    def __init__(s):
        super().__init__(); s.oslo=None; s.water=[]; s.park=[]; s.wood=[]
    def area(s, a):
        t = a.tags
        try:
            kind = None
            if t.get('natural')=='water' or t.get('waterway')=='riverbank' or t.get('landuse') in ('reservoir','basin'): kind='water'
            elif t.get('leisure') in ('park','garden','playground','pitch') or t.get('landuse') in ('cemetery','grass','recreation_ground','village_green') : kind='park'
            elif t.get('landuse')=='forest' or t.get('natural') in ('wood','scrub'): kind='wood'
            if kind:
                g = shapely.wkb.loads(wkb.create_multipolygon(a), hex=True)
                getattr(s, kind).append(g)
        except Exception as e:
            pass
# Oslo-grensen: relasjonen er klippet av uttrekket (som slutter ved 60.04 N), så vi setter den sammen
# av medlemsveiene som finnes og lukker langs uttrekkets kant.
from shapely.ops import polygonize, unary_union
from shapely.geometry import box
class Rel(osmium.SimpleHandler):
    def __init__(s): super().__init__(); s.ids=set()
    def relation(s, r):
        if r.id == 2775550: s.ids = {m.ref for m in r.members if m.type=='w'}
rel = Rel(); rel.apply_file(src)
class RelWays(osmium.SimpleHandler):
    def __init__(s): super().__init__(); s.lines=[]
    def way(s, w):
        if w.id in rel.ids:
            try: s.lines.append(LineString([(n.lon, n.lat) for n in w.nodes]))
            except osmium.InvalidLocationError: pass
rw = RelWays(); rw.apply_file(src, locations=True, idx='flex_mem')
frame = box(10.40, 59.75, 11.10, 60.04)
regions = list(polygonize(unary_union(rw.lines + [frame.exterior])))
oslo = next(g for g in regions if g.contains(Point(10.75, 59.913)))
print('oslo boundary from', len(rw.lines), 'ways; bounds', oslo.bounds, file=sys.stderr)
h = Areas(); h.apply_file(src, locations=True, idx='flex_mem')
po = prep(oslo)
print('oslo area ok', oslo.bounds, 'water', len(h.water), 'park', len(h.park), 'wood', len(h.wood), file=sys.stderr)

class Ways(osmium.SimpleHandler):
    def __init__(s):
        super().__init__(); s.streets=defaultdict(list); s.paths=[]; s.rail=[]; s.coast=[]; s.rivers=[]; s.use=defaultdict(int)
    def way(s, w):
        t = w.tags; hw = t.get('highway'); name = t.get('name')
        try:
            pts = [(n.lat, n.lon, n.ref) for n in w.nodes]
        except osmium.InvalidLocationError:
            return
        if len(pts) < 2: return
        if t.get('natural') == 'coastline':
            s.coast.append(pts); return
        ls = LineString([(p[1], p[0]) for p in pts])
        if not po.intersects(ls): return
        if hw in HW and name and t.get('area') != 'yes':
            s.streets[name.strip()].append(pts)
            for p in pts: s.use[p[2]] += 1
        elif hw in PATH and t.get('area') != 'yes' and t.get('footway') not in ('sidewalk','crossing','traffic_island') and t.get('cycleway') not in ('crossing',) and t.get('path') not in ('sidewalk','crossing'):
            s.paths.append(pts)
            for p in pts: s.use[p[2]] += 1
        elif t.get('railway') in RAIL and t.get('service') is None:
            s.rail.append(pts)
        elif t.get('natural') == 'coastline':
            s.coast.append(pts)
        elif t.get('waterway') in ('river','stream'):
            s.rivers.append(pts)
wh = Ways(); wh.apply_file(src, locations=True, idx='flex_mem')
print('streets', len(wh.streets), 'paths', len(wh.paths), 'rail', len(wh.rail), 'coast', len(wh.coast), file=sys.stderr)

import math
def dp(P, tol):
    if len(P) < 3: return P
    k = math.cos(math.radians(P[0][0]))*111320
    keep=[False]*len(P); keep[0]=keep[-1]=True; st=[(0,len(P)-1)]
    while st:
        i,j = st.pop(); ax,ay=P[i][1]*k,P[i][0]*111320; dx,dy=P[j][1]*k-ax,P[j][0]*111320-ay; l=dx*dx+dy*dy; md=0; mi=-1
        for m in range(i+1,j):
            x,y=P[m][1]*k-ax,P[m][0]*111320-ay; tt=max(0,min(1,(x*dx+y*dy)/l)) if l else 0
            d=math.hypot(x-tt*dx,y-tt*dy)
            if d>md: md,mi=d,m
        if md>tol: keep[mi]=True; st+= [(i,mi),(mi,j)]
    return [p for p,kk in zip(P,keep) if kk]
def simp_graph(pts, tol=1.0):
    # behold noder som deles med andre veier (kryss), forenkle mellom dem
    out=[]; start=0
    for i in range(1,len(pts)):
        if i==len(pts)-1 or wh.use[pts[i][2]]>1:
            seg = dp([(p[0],p[1]) for p in pts[start:i+1]], tol)
            out.extend(seg if not out else seg[1:]); start=i
    return [[round(a,5),round(b,5)] for a,b in out]
def simp(pts, tol):
    return [[round(a,5),round(b,5)] for a,b in dp([(p[0],p[1]) for p in pts], tol)]

with open(outdir+'/gater.json','w') as f:
    f.write('[\n'); first=True
    for name in sorted(wh.streets):
        rec = [name, [simp_graph(p) for p in wh.streets[name]]]
        f.write(('' if first else ',\n')+json.dumps(rec, ensure_ascii=False, separators=(',',':'))); first=False
    f.write('\n]\n')

def polys(geoms, tol, minarea):
    out=[]
    for g in geoms:
        if not po.intersects(g): continue
        g = g.simplify(tol/111320*1.5, preserve_topology=True)
        for pg in getattr(g,'geoms',[g]):
            if pg.is_empty or pg.area*111320*55000 < minarea: continue
            rings=[pg.exterior]+list(pg.interiors)
            out.append([[[round(y,5),round(x,5)] for x,y in r.coords] for r in rings])
    return out
bg = []
for kind, geoms, tol, mina in (('vann',h.water,3,300),('park',h.park,3,600),('skog',h.wood,8,8000)):
    for p in polys(geoms, tol, mina): bg.append({'k':kind,'g':p})
for kind, lines, tol in (('kyst',[c for c in wh.coast if po.intersects(LineString([(p[1],p[0]) for p in c]))],3),('elv',wh.rivers,3),('bane',wh.rail,3)):
    for p in lines: bg.append({'k':kind,'g':simp(p,tol)})
for p in wh.paths: bg.append({'k':'sti','g':simp_graph(p, 2.0)})
# Hav: del uttrekket opp langs kystlinjen; flater til høyre for kystlinjen er sjø.
from shapely.ops import linemerge, nearest_points
coast = unary_union([LineString([(p[1],p[0]) for p in c]) for c in wh.coast])
faces = list(polygonize(unary_union([coast, frame.exterior])))
coast_segs = []
for c in wh.coast:
    for i in range(1,len(c)): coast_segs.append(((c[i-1][1],c[i-1][0]),(c[i][1],c[i][0])))
from shapely import STRtree
segl = [LineString(sg) for sg in coast_segs]; tree = STRtree(segl)
sea = []
for f in faces:
    rp = f.representative_point()
    i = tree.nearest(rp); (ax,ay),(bx,by) = coast_segs[i]
    if (bx-ax)*(rp.y-ay) - (by-ay)*(rp.x-ax) < 0: sea.append(f)
seaU = unary_union(sea).intersection(box(*oslo.buffer(0.02).bounds))
print('sea faces', len(sea), 'of', len(faces), file=sys.stderr)
seaS = seaU.simplify(3/111320*1.5, preserve_topology=True)
for pg in getattr(seaS,'geoms',[seaS]):
    if pg.is_empty: continue
    bg.insert(0, {'k':'hav','g':[[[round(y,5),round(x,5)] for x,y in r.coords] for r in [pg.exterior]+list(pg.interiors)]})
ob = oslo.simplify(0.0001)
for pg in getattr(ob,'geoms',[ob]): bg.append({'k':'grense','g':[[round(y,5),round(x,5)] for x,y in pg.exterior.coords]})
with open(outdir+'/bakgrunn.json','w') as f:
    f.write('[\n'+',\n'.join(json.dumps(r,separators=(',',':')) for r in bg)+'\n]\n')
print('done', file=sys.stderr)
