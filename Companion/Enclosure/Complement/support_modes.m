function trials=support_modes(folder,root,names)
tolerance=2e-4;
trials=table;fields=table;
for name=names(:)'
 source=fullfile(root,name,'table_C3D8_contact_increment_history.csv');
 v=readtable(source,'TextType','string');
 v=v(strcmpi(string(v.weight_comparison_applies),"True")&v.step_time_s>0,:);
 assert(height(v)>0&&all(v.constant_step_weight_N>0)&&all(diff(v.step_index)>=0))
 weight=v.constant_step_weight_N;spring=zeros(height(v),1);
 if ismember('spring_force_N',v.Properties.VariableNames),spring=v.spring_force_N;end
 reaction=v.RP_RF3_N;contact=-v.sum_contact_CFN3_N;
 a=reaction+spring-weight;b=contact+spring-weight;
 avg=(a+b)/2;dif=(a-b)/2;err=max(abs(a),abs(b));gap=abs(reaction-contact);
 assert(max(abs(err-abs(avg)-abs(dif)))<1e-13&&max(abs(gap-2*abs(dif)))<1e-13)
 hit=(err>tolerance)&(gap<=tolerance);
 row=table(repmat(name,height(v),1),v.step_index,v.step_time_s,v.time_s,weight,spring,reaction,contact,a,b,avg,dif,err,gap, ...
  'VariableNames',{'Case','Step','Local_s','Time_s','Weight_N','Spring_N','Reaction_N','Contact_N','First_N','Second_N','Mean_N','HalfDifference_N','Peak_N','Gap_N'});
 [pe,i]=max(err);
 trial=table(name,height(v),nnz(gap>tolerance),nnz(err>tolerance),nnz(hit),...
  max(abs(avg)),max(abs(dif)),pe,gap(i),v.step_index(i),v.step_time_s(i),weight(i),100*pe/weight(i),...
  'VariableNames',{'Case','Increments','PairFailures','WeightFailures','Hidden','MaxMean_N','MaxHalfDifference_N','Peak_N','GapAtPeak_N','Step','Local_s','Weight_N','PeakPercent'});
 z=readtable(fullfile(root,name,'equilibrium.csv'),'TextType','string');
 assert(sum(z.ConstantWeightCount)==height(v))
 assert(abs(max(z.ReactionWeight_N)-max(abs(a)))<1e-12&&abs(max(z.ContactWeight_N)-max(abs(b)))<1e-12)
 trials=[trials;trial];fields=[fields;row];
end
writetable(trials,fullfile(folder,'support_modes.csv'))
writetable(fields,fullfile(folder,'support_increments.csv'))
end

