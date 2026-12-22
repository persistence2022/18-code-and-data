function methods=ext_controller_methods(cfg)
methods=struct('name','reference','mode','fixed','block',1,'tolerance',NaN);
for seconds=[.5 1 2 4 8 16]
 methods(end+1)=struct('name',strrep(sprintf('fixed%gs',seconds),'.','p'),'mode','fixed','block',round(seconds/cfg.dt),'tolerance',NaN);
end
for mode={'embedded','residual','micro_trigger'}
 for tolerance=[.1 .5 1 2 5 10 17.5]
  methods(end+1)=struct('name',strrep(sprintf('%s%g',mode{1},tolerance),'.','p'),'mode',mode{1},'block',round(16/cfg.dt),'tolerance',tolerance);
 end
end
end
