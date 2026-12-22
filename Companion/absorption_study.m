function result=absorption_study(home,out)
src=fullfile(home,'Computation');
path=fullfile(src,'12_Extension_Weld','Absorption');
obs=readtable(fullfile(src,'thick_plate_study','data','exp_wang_temperature.csv'));
labels=[-30 30 -10 10 -50 50 -70 70 -90 90];
settings=["centre","mean","imbalance","selected","selected_gauss"];
design=[.338 0;.380 0;.338 .25;.280 .400;.280 .400];
values=table();d=cell(1,5);E=zeros(5,10);
for i=1:5
 pred=readtable(fullfile(path,settings(i)+".csv"));
 v=[];
 for j=1:10
  [t,r]=delta(obs,pred,labels(j));
  wt=([diff(t);0]+[0;diff(t)])/2/(t(end)-t(1));
  E(i,j)=sqrt(sum(wt.*r.^2));
  if j<3
   v=[v;r.*sqrt(wt/2)];
   if i==1,shared{j}=t;else,assert(isequal(shared{j},t));end
  end
  row=table(settings(i),labels(j),t(1),t(end),numel(t),E(i,j),'VariableNames',{'source','label_mm','start_s','end_s','samples','RMSE_C'});
  values=[values;row];
 end
 d{i}=v;
end
g=[(d{2}-d{1})/.042,(d{3}-d{1})/.25];
[x,y]=ndgrid(.2:.001:.55,-.4:.002:.4);
z=[x(:)-.338,y(:)];
plain=sum((z*(g'*g)).*z,2)+2*z*(g'*d{1})+d{1}'*d{1};
cost=plain+sum((z.*[30 10]).^2,2);
[~,k]=min(cost);[~,l]=min(plain);
ind=[k;l];
assert(max(abs([x(k) y(k)]-design(4,:)))<1e-12)
result=table(["penalized";"unpenalized"],x(ind),y(ind),sqrt(plain(ind)),cost(ind),'VariableNames',{'criterion','mean_parameter','asymmetry','predicted_RMSE_C','penalized_objective_C2'});
writetable(result,fullfile(out,'minima.csv'))
writetable(values,fullfile(out,'channel_errors.csv'))
cases=table(settings',design(:,1),design(:,2),sqrt(mean(E(:,1:2).^2,2)),sqrt(mean(E(:,3:end).^2,2)),'VariableNames',{'source','mean_parameter','asymmetry','fit_RMSE_C','other_RMSE_C'});
writetable(cases,fullfile(out,'temperature_errors.csv'))
end
function [t,r]=delta(exp,cal,label)
p=exp(exp.label_distance_mm==label,:);q=cal(cal.label_distance_mm==label,:);
[x,~,i]=unique(p.time_s);a=accumarray(i,p.temperature_C,[],@mean);
[y,~,j]=unique(q.time_s);b=accumarray(j,q.temperature_C,[],@mean);
lo=max(x(1),y(1));hi=min(x(end),y(end));
assert(hi-lo>0)
t=unique([lo;(ceil(lo):floor(hi))';hi]);
r=interp1(y,b,t)-interp1(x,a,t);
assert(all(isfinite(r)))
end
