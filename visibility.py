"""Planning windows for the candidate. Offline astropy. No telescope time implied."""
import csv,json
from pathlib import Path
import numpy as np
from astropy import units as u
from astropy.time import Time
from astropy.coordinates import EarthLocation, SkyCoord, AltAz, get_sun, get_body
from astropy.utils import iers
iers.conf.auto_download=False
root=Path(__file__).resolve().parent
model=json.loads((root/'summary.json').read_text())['refit']
target=SkyCoord(50.5921172*u.deg,-64.4441768*u.deg)
# Approximate regional points plus rounded coordinates from https://lco.global/observatory/sites/
sites={'Mackenzie Basin NZ':(170.47,-43.99,1000),'Southern Tasmania':(147.29,-42.43,400),'Perth region':(116,-32,100),'Siding Spring':(149.071,-31.2733,1116),'Sutherland':(20.81,-32.38,1760),'Cerro Tololo':(-70.8048,-30.1674,2198)}
cycles=np.arange(28,31)
h=np.column_stack((np.ones(len(cycles)),cycles))
scatter=np.sqrt(np.diag(h@np.array(model['covariance_days2'])@h.T))*1440
btjd=model['epoch_btjd']+cycles*model['period_days']
rows=[]
for name,(lon,lat,height) in sites.items():
    site=EarthLocation.from_geodetic(lon*u.deg,lat*u.deg,height*u.m)
    b=Time(btjd+2457000,format='jd',scale='tdb',location=site)
    mid=b.utc
    for _ in range(3):mid=(b-mid.light_travel_time(target)).utc
    assert np.max(abs((mid.tdb+mid.light_travel_time(target)-b).sec))<0.02
    # Nominal ±2.75 h from the S96 fit. Assess a three-hour window about each edge.
    offsets=np.arange(-285,286,5)
    t=mid[:,None]+offsets[None,:]*u.min
    frame=AltAz(obstime=t,location=site,pressure=0*u.hPa)
    altitude=target.transform_to(frame)
    sun=get_sun(t).transform_to(frame)
    moon=get_body('moon',t,location=site).transform_to(frame)
    distance=altitude.separation(moon).deg
    for i,n in enumerate(cycles):
        for edge,center in [('ingress',-165),('midpoint',0),('egress',165)]:
            sel=abs(offsets-center)<=90
            low=altitude.alt.deg[i,sel].min()
            high=sun.alt.deg[i,sel].max()
            sep=distance[i,sel].min()
            rows.append(dict(cycle=int(n),mid_btjd=round(btjd[i],6),formal_min=round(scatter[i],2),site=name,
                             mid_utc=mid[i].isot[:16],window=edge,begin_utc=t[i,sel][0].isot[:16],end_utc=t[i,sel][-1].isot[:16],
                             min_alt_deg=round(low,1),max_sun_deg=round(high,1),min_moon_sep_deg=round(sep,1),
                             passes=int(low>=30 and high<=-18 and sep>=40)))
with (root/'followup.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
