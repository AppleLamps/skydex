from urllib.parse import urlencode
from urllib.request import urlopen
from concurrent.futures import ThreadPoolExecutor
import sys
url='https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/cadcbin/ssos/ssosclf.pl'
ranges=[('2004-01-01','2015-04-18'),('2015-04-19','2023-03-01'),('2023-03-01','2023-06-08'),('2023-06-09','2026-12-18')]
def f(pair):
    start,stop=pair
    b=dict(search='orbel',epoch='2460103.5',a='214.669879',e='.8938037',i='110.38132',longi='198.54692',peri='51.71898',anom='358.98376039',epoch1=start,epoch2=stop,eellipse='45',eunits='arcseconds',extres='yes',format='tsv')
    try:
        s=urlopen(url+'?'+urlencode(b),timeout=85).read().decode()
        open('ssois_'+start+'.tsv','w').write(s)
        print(start,len(s),s[:300].replace('\n',' '),flush=True)
    except Exception as e:print(start,e,flush=True)
with ThreadPoolExecutor(4) as p:list(p.map(f,ranges))
