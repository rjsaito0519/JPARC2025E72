  std::ifstream in("states.txt");
  std::ofstream stream("grid.csv");
  stream<<std::setprecision(17)<<"id,jac,i,s_cm,p_gev,native_ns,error_cm,gap_mm,dp_gev\n";
  double L,x,y,z,px,py,pz,X,Y,Z,P,Q,R;
  int id,pdg;
  int count=0;
  while(in>>id>>pdg>>L>>x>>y>>z>>px>>py>>pz>>X>>Y>>Z>>P>>Q>>R) {
    if(++count>8) return 2;
    genfit::RKTrackRep rep(pdg);
    genfit::StateOnPlane start(&rep);
    start.setPosMom(TVector3(-x/10,(z+143)/10,y/10),TVector3(px,py,pz));
    start.setTime(0);
    for(bool jac:{true,false}) for(int i=0;i<=32;++i) {
      auto state=start;
      const double target=i*L/32;
      try {
        const double s=i?state.extrapolateBy(target,false,jac):0;
        const double gap=(state.getPos()-TVector3(-X/10,(Z+143)/10,Y/10)).Mag()*10;
        const double dp=(state.getMom()-TVector3(P,Q,R)).Mag();
        stream<<id<<','<<jac<<','<<i<<','<<s<<','<<state.getMom().Mag()<<','<<state.getTime()
              <<','<<s-target<<','<<gap<<','<<dp<<'\n';
      } catch(const genfit::Exception&){std::cerr<<"failed "<<id<<' '<<jac<<' '<<i<<'\n';}
    }
  }
  return count==8 && stream.good()?0:1;
}
