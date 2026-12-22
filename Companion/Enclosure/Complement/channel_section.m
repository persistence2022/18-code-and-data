function result=channel_section(folder)
m=growth_model;
ref=readtable(fullfile(folder,'Channels_Reference.csv'));
fine=readtable(fullfile(folder,'Channels_Fine.csv'));
coords=readtable(fullfile(folder,'ChannelGeometry.csv'));
assert(isequal(ref.Channel,fine.Channel,coords.Channel))
C=m.con;xyz=m.xyz;z=11.75;
lo=xyz(C(:,1),3);hi=xyz(C(:,5),3);ind=find(lo<z & z<hi);
assert(numel(ind)==500)
r=(z-lo(ind))./(hi(ind)-lo(ind));
X=zeros(numel(ind),4);Y=X;
for j=1:4
 x=xyz(C(ind,j),:);y=xyz(C(ind,j+4),:);
 p=x+r.*(y-x);
 assert(max(abs(p(:,3)-z))<1e-10)
 X(:,j)=p(:,1);Y(:,j)=p(:,2);
end
result=[table(ind,repmat(z,numel(ind),1),m.pass(ind),'VariableNames',{'Element','Z','Pass'}),...
 array2table([X Y],'VariableNames',{'X1','X2','X3','X4','Y1','Y2','Y3','Y4'})];
for k=1:2
 name="Reference";t=ref;if k==2,name="Fine";t=fine;end
 [a,b]=max(reshape(t.Gain,4,[]),[],1);
 ch=4*(ind-1)+b(ind)';
 assert(max(abs(t.Gain(ch)-a(ind)'))<1e-11)
 result.(name+"Score")=t.Gain(ch);
 result.(name+"Angle")=coords.Angle(ch);
 result.(name+"Channel")=ch;
end
writetable(result,fullfile(folder,'ChannelSection.csv'))
end
