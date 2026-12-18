"""Check H1 L1 V1 plane-front travel times in the O3a data of release 28.

Positive delay AB means B is later than A. The input RA, Dec describe the
direction of propagation in the equatorial GMST convention, opposite the
source coordinates expected by lal.ArrivalTimeDiff. Chords are used.
Reference implementation in lalsuite 8.0.2, revision
https://git.ligo.org/lscsoft/lalsuite/-/tree/50d5e070c8ba5fa649121580df53e734cb6223c4/lal/lib
Files tools/LALDetectors.h, date/TimeDelay.c, date/XLALSiderealTime.c.
"""
import argparse
import csv
import itertools
import math
import sys

import lal
from astropy import units as u
from astropy.time import Time
from astropy.utils import iers

# ECEF metres as published by LAL. Compare against runtime detector metadata.
SITES = {
    'H1': (-2161414.92636, -3834695.17889, 4600350.22664),
    'L1': (-74276.0447238, -5496283.71971, 3224257.01744),
    'V1': (4546374.099, 842989.697626, 4378576.96241),
}
STARTS = (1238175744, 1238179840, 1238302720, 1238331392, 1238396928, 1238401024)
C = 299792458
DETS = {x.frDetector.prefix: x for x in lal.CachedDetectors}
PAIRS = list(itertools.combinations(SITES, 2))
iers.conf.auto_download = False


def analytic_gmst(gps):
    # GPS-UTC is 18 s for the whole O3a archive, fixed here deliberately.
    days = (gps - 18) / 86400 - 7300.5  # epoch GPS JD 2444244.5 vs J2000 2451545.0
    t = days / 36525
    return math.radians((280.46061837 + 360.98564736629 * days +
                         0.000387933 * t**2 - t**3 / 38710000) % 360)


def lags(ra, dec, theta, rate):
    p = (math.cos(dec)*math.cos(ra-theta), math.cos(dec)*math.sin(ra-theta), math.sin(dec))
    return [sum((t-s)*v for s,t,v in zip(SITES[a],SITES[b],p)) * rate/C for a,b in PAIRS]


def check(ra_deg, dec_deg, epochs, fs, beta):
    rate=fs/beta
    ra, dec = map(math.radians, (ra_deg, dec_deg))
    src_ra, src_dec = (ra+math.pi) % math.tau, -dec
    times = Time(epochs, format='gps')
    with iers.earth_orientation_table.set(iers.IERS_B.open()):
        # Same sidereal convention as LAL, using the IERS-B UT1 correction.
        angles = times.sidereal_time('mean', longitude='greenwich', model='IAU1982').to_value(u.rad)
    for name, coord in SITES.items():
        if math.dist(DETS[name].location, coord)>1e-5:
            raise ValueError('Unexpected vertex '+name)
    out = csv.writer(sys.stdout, lineterminator='\n')
    out.writerow(['gps','ra_deg','dec_deg','pair','sample_rate_hz','speed_over_c','distance_m','max_delay_ms','max_samples',
                  'gmst_deg','geometric_samples','lal_samples','astropy_ut1_samples'])
    max_lal = max_ut = 0.
    for gps,ut_angle in zip(epochs, angles):
        gpstime = lal.LIGOTimeGPS(gps)
        theta = analytic_gmst(gps)
        geo, ut = lags(ra, dec, theta, rate), lags(ra, dec, ut_angle, rate)
        assert abs(geo[0]+geo[2]-geo[1]) < 1e-11
        for k,(a,b) in enumerate(PAIRS):
            dist=math.dist(SITES[a],SITES[b])
            ref=rate*lal.ArrivalTimeDiff(DETS[b].location, DETS[a].location, src_ra, src_dec, gpstime)
            max_lal=max(max_lal,abs(ref-geo[k]))
            max_ut=max(max_ut,abs(ut[k]-geo[k]))
            assert abs(geo[k])<=dist*rate/C+1e-10
            assert abs(dist/C*1e9-lal.LightTravelTime(DETS[a],DETS[b]))<1.01
            out.writerow([gps,ra_deg,dec_deg,a+b,fs,beta]+[f'{v:.10f}' for v in
                         (dist,dist*1e3/C/beta,dist*rate/C,math.degrees(theta),geo[k],ref,ut[k])])
    print(f'max |analytic - LAL| = {max_lal:.8g} samples; '
          f'max |analytic - IERS-B| = {max_ut:.8g} samples',file=sys.stderr)
    assert max_lal<1e-6 and max_ut<0.01


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--ra',type=float,default=120.)
    parser.add_argument('--dec',type=float,default=30.)
    parser.add_argument('--gps',type=int,nargs='+')
    parser.add_argument('--fs',type=int,choices=(1024,4096),default=4096)
    parser.add_argument('--beta',type=float,choices=(.5,1.,2.),default=1.)
    parser.add_argument('--stride',type=int,choices=(32,256),default=32)
    opt=parser.parse_args()
    epochs=opt.gps or [s+opt.stride//2+opt.stride*k for s in STARTS for k in range(4096//opt.stride)]
    if min(epochs)<1238166018 or max(epochs)>=1253977218:
        parser.error('Expected O3a GPS epochs')
    check(opt.ra,opt.dec,epochs,opt.fs,opt.beta)
