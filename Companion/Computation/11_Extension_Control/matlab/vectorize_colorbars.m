function vectorize_colorbars(fig,map)
                                                                         
                                                                         
if nargin<2,map=parula(128);end
assert(size(map,2)==3 && all(map(:)>=0 & map(:)<=1),'Supply the exact RGB colormap used by the axes');
drawnow;bars=findall(fig,'Type','ColorBar');
for j=1:numel(bars)
 b=bars(j);if strcmp(b.Visible,'off'),continue;end
 b.Units='normalized';position=b.Position;limits=b.Limits;ticks=b.Ticks;tickLabels=b.TickLabels;label=b.Label.String;font=b.FontName;fontsize=b.FontSize;
 vertical=ismember(b.Location,{'east','eastoutside','west','westoutside'});
 assert(vertical || ismember(b.Location,{'north','northoutside','south','southoutside'}),'Use a standard horizontal or vertical colorbar location');
 b.Visible='off';
 ax=axes(fig,'Units','normalized','Position',position,'Color','none','FontName',font,'FontSize',fontsize,'Box','on','LineWidth',.5,'TickDir','out','Tag','EditableVectorColorbar');
 hold(ax,'on');edges=linspace(limits(1),limits(2),size(map,1)+1);
 if vertical
  set(ax,'XLim',[0 1],'YLim',limits,'XTick',[],'YTick',ticks,'YTickLabel',tickLabels,'YAxisLocation','right','YDir',b.Direction);
  for k=1:size(map,1),rectangle(ax,'Position',[0 edges(k) 1 edges(k+1)-edges(k)],'FaceColor',map(k,:),'EdgeColor','none');end
  ylabel(ax,label,'FontName',font,'FontSize',fontsize,'Interpreter',b.Label.Interpreter);
 else
  set(ax,'XLim',limits,'YLim',[0 1],'YTick',[],'XTick',ticks,'XTickLabel',tickLabels,'XAxisLocation','bottom','XDir',b.Direction);
  for k=1:size(map,1),rectangle(ax,'Position',[edges(k) 0 edges(k+1)-edges(k) 1],'FaceColor',map(k,:),'EdgeColor','none');end
  xlabel(ax,label,'FontName',font,'FontSize',fontsize,'Interpreter',b.Label.Interpreter);
 end
 ax.Layer='top';
end
drawnow;
end
