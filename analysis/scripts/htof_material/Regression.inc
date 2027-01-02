  std::ifstream in("states.txt");
  std::ofstream out("points.csv");
  out.exceptions(std::ios::badbit | std::ios::failbit);
  int id,pdg,run,track,cluster,plane,segment;
  unsigned event;
  long long entry;
  double L,x,y,z,px,py,pz,X,Y,Z,P,Q,R;
  unsigned count=0;
  while(in>>run>>event>>entry>>track>>cluster>>plane>>segment
          >>id>>pdg>>L>>x>>y>>z>>px>>py>>pz>>X>>Y>>Z>>P>>Q>>R){
    if (++count>10) return 2;
    genfit::RKTrackRep rep(pdg);
    genfit::MeasuredStateOnPlane start(&rep), end(&rep);
    start.setPosMom(TVector3(-x/10,(z+143)/10,y/10),TVector3(px,py,pz));
    end.setPosMom(TVector3(-X/10,(Z+143)/10,Y/10),TVector3(P,Q,R));
    start.setTime(0);
    // No time retained in the serialized crossing. Never manufacture it.
    end.setTime(std::numeric_limits<double>::quiet_NaN());
    const auto before=start.getMom();
    const auto points=htof_material::sample(start,end,L,pdg,32);
    if(points.size()!=33 || (start.getMom()-before).Mag()>1e-12) return 3;
    htof_material::write_points(out,run,event,entry,id,track,cluster,plane,segment,
                                pdg,L,"sampled",points);
  }
  out.close();
  return count==10?0:4;
}
