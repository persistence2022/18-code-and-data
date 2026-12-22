function S=s2_scenarios(cfg)
k=0;S=repmat(struct('id','','rho',0,'asymmetry',0,'spacing',0),0,1);
for rho=cfg.rhos
 for a=cfg.asymmetries
  for s=cfg.spacings
   k=k+1;S(k)=struct('id',sprintf('S%02d',k),'rho',rho,'asymmetry',a,'spacing',s);
  end
 end
end
end
