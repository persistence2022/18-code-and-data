function [left,right]=angle_bounds(visible,hidden,radius)
assert(all([visible hidden radius]>=0))
v=hypot(visible,hidden);assert(v>0)
a=atan2(visible,hidden);d=asin(min(1,radius/v));
left=sin(max(0,a-d))^2;right=sin(min(pi/2,a+d))^2;
end
