
function [J,Ypred,E,Xfilt] = FourTankPEM(theta,Y,U,us,p,Fbar,aF,sigmaOU,Ts,R,stdF)

p(1:4) = theta(:);

A_tank = p(5:8);
gamma = p(9:10);
g = p(11);
rho = p(12);

% Candidate steady state
q3 = (1-gamma(2))*us(2) + Fbar(1);
q4 = (1-gamma(1))*us(1) + Fbar(2);

qss = [gamma(1)*us(1)+q3;
       gamma(2)*us(2)+q4;
       q3;
       q4];

hss = (qss./p(1:4)).^2/(2*g);

xhat = [rho*A_tank.*hss;Fbar];
P = diag([5*rho*A_tank;stdF*ones(2,1)].^2);

N = size(U,2);

Ypred = zeros(2,N+1);
E = zeros(2,N+1);
Xfilt = zeros(6,N+1);

J = 0;

for k = 1:N+1

    if k == 1
        uPrevious = us;
        elapsedTime = 0;
    else
        uPrevious = U(:,k-1);
        elapsedTime = Ts;
    end

    [xhat,P,e,Re] = FourTankCDEKF( ...
        Y(:,k),uPrevious,xhat,P,p,Fbar, ...
        aF,sigmaOU,elapsedTime,R);

    Xfilt(:,k) = xhat;
    E(:,k) = e;
    Ypred(:,k) = Y(:,k)-e;

    L = chol(Re,'lower');
    whitened = L\e;

    J = J + sum(log(diag(L))) ...
        + 0.5*(whitened'*whitened);

end

end
