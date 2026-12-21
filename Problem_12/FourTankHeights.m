function h = FourTankHeights(x,p)
% Convert four tank masses to all four heights, including unmeasured tanks.
% Only h1,h2 are measured; use FourTankSensors for the measurements.
h = x(1:4)./(p(12)*p(5:8));
end
