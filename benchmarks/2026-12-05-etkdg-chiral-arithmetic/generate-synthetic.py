import json,random,sys
from pathlib import Path
r=random.Random(20261205);cases=[]
for i in range(2000):
 n=r.randrange(4,20);coords=[r.uniform(-5.,5.) for _ in range(n*4)];terms=[]
 for _ in range(r.randrange(1,11)):
  signs=r.choice([True,False]);terms.append({'indices':r.sample(range(n),4),'lower':5. if signs else -100.,'upper':100. if signs else -5.,'weight':r.choice([.2,1.])})
 cases.append({'index':i,'case':'synthetic','coords':coords,'terms':terms})
Path(sys.argv[1]).write_text(json.dumps({'seed':20261205,'cases':cases},separators=(',',':'))+'\n');print('cases',len(cases),'terms',sum(len(x['terms']) for x in cases))
