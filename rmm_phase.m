function [phase,amplitude]=rmm_phase(RMMs)
% WH04 octants on reference-oriented axes. Weak days retain their octant.
% At a boundary choose the sector counterclockwise from the boundary.
validateattributes(RMMs,{'numeric'},{'real','2d','nrows',2});
x=double(RMMs(1,:));
y=double(RMMs(2,:));
amplitude=hypot(x,y);
phase=mod(floor(atan2d(y,x)/45)+4,8)+1;
ok=isfinite(x) & isfinite(y);
phase(~ok | amplitude==0)=nan;
amplitude(~ok)=nan;
end
