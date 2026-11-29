"""Source-backed road geometry, explicit staging and last-mile assumptions."""
from pathlib import Path
import json,math
import numpy as np,pandas as pd,networkx as nx
from shapely.geometry import shape,box,LineString
from shapely.ops import unary_union
from scipy.spatial import cKDTree
from scipy.io import savemat
ROOT=Path(__file__).resolve().parents[1]; Q4=ROOT.parent/'APMCM_Q4_Official'; O=ROOT/'results';O.mkdir(exist_ok=True)
def main():
 S=pd.read_csv(Q4/'results/rescue_sectors.csv');lines=[];roi=shape(json.loads((Q4/'data/study_aoi_utm49.geojson').read_text('utf8'))['features'][0]['geometry']);domain=roi.buffer(5000)
 for f in (Q4/'data/vectors').glob('*.geojson'):
  if not any(k in f.name for k in ['县道','国道','省道','高速']):continue
  for ft in json.loads(f.read_text('utf8'))['features']:
   g=shape(ft['geometry']).intersection(domain)
   if g.is_empty:continue
   lines.extend(list(g.geoms) if g.geom_type=='MultiLineString' else [g])
 network=unary_union(lines);parts=list(network.geoms) if network.geom_type=='MultiLineString' else [network];G=nx.Graph()
 # Exact line intersections are split by unary_union; endpoint rounding is explicit 5m topology tolerance.
 for line in parts:
  if line.geom_type!='LineString':continue
  xy=list(line.coords)
  for a,b in zip(xy[:-1],xy[1:]):
   u=tuple(np.round(np.array(a)/5)*5);v=tuple(np.round(np.array(b)/5)*5)
   if u!=v:G.add_edge(u,v,length=float(np.linalg.norm(np.array(a)-b)))
 comps=sorted(nx.connected_components(G),key=len,reverse=True);fullnodes=G.number_of_nodes();G=G.subgraph(comps[0]).copy();nodes=np.array(list(G.nodes));tree=cKDTree(nodes)
 # Analysis staging nodes are northern/southern extremes of the mapped main component.
 depot=[tuple(nodes[np.argmax(nodes[:,1])]),tuple(nodes[np.argmin(nodes[:,1])])];dep=np.array(depot)
 rows=[];routes=[]
 for s in S.itertuples():
  dist,idx=tree.query([s.x_center,s.y_center]);target=tuple(nodes[idx])
  for m,d in enumerate(depot,1):
   path=nx.shortest_path(G,d,target,weight='length');road=sum(G.edges[u,v]['length'] for u,v in zip(path[:-1],path[1:]));hours=road/20000+float(dist)/5000;lead=max(1,math.ceil(hours/6))
   rows.append(dict(supplier=m,zone=s.zone,road_km=road/1000,lastmile_km=float(dist)/1000,total_km=(road+dist)/1000,travel_hours=hours,lead_periods=lead,unit_cost=1+(road+dist)/1000,network_x=target[0],network_y=target[1]))
   for k,(x,y) in enumerate(path+[(s.x_center,s.y_center)]):routes.append(dict(supplier=m,zone=s.zone,sequence=k,x=x,y=y,is_lastmile=k==len(path)))
 R=pd.DataFrame(rows);R.to_csv(O/'transport_routes.csv',index=False);pd.DataFrame(routes).to_csv(O/'route_vertices.csv',index=False);S.to_csv(ROOT/'data/demand_sectors.csv',index=False)
 edges=[]
 for k,(a,b) in enumerate(G.edges):edges.extend([(k,*a),(k,*b),(k,np.nan,np.nan)])
 E=pd.DataFrame(edges,columns=['edge','x','y']);E.to_csv(O/'road_network_vertices.csv',index=False);pd.DataFrame(dict(supplier=[1,2],x=dep[:,0],y=dep[:,1],status=['assumed staging node on mapped road']*2)).to_csv(O/'staging_nodes.csv',index=False)
 info=dict(topology_tolerance_m=5,buffer_m=5000,full_graph_nodes=fullnodes,components=len(comps),main_component_nodes=len(G),main_component_edges=G.number_of_edges(),speed_road_kmh_assumed=20,speed_lastmile_kmh_assumed=5,period_hours=6,staging='two assumed northern/southern extremes, not observed warehouses',lastmile='straight connector to mapped road node; feasibility not field verified',road_source='NCDC event base GIS county/national/provincial/highway vector layers',distance_range_km=[float(R.total_km.min()),float(R.total_km.max())],max_lastmile_km=float(R.lastmile_km.max()))
 (O/'network_protocol.json').write_text(json.dumps(info,indent=2));print(json.dumps(info,indent=2))
 savemat(O/'network_maps.mat',dict(road_x=E.x.to_numpy(),road_y=E.y.to_numpy(),depot_x=dep[:,0],depot_y=dep[:,1],zone_x=S.x_center.to_numpy(),zone_y=S.y_center.to_numpy(),exposed=S.exposed_people_central.to_numpy()))
if __name__=='__main__':main()
