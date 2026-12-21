function [Z,du]=mpc_predict(d,x,U,previous)
% Z(:,1) is the forecast for k+1. du(:,1) is the move applied at k.
Z=reshape(d.Phi*x+d.Gamma*U(:),2,[]);
du=reshape(d.L*U(:)-d.E*previous,2,[]);
end
