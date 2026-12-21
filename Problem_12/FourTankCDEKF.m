function [xhat,P,e,Re] = FourTankCDEKF(y,u,xhat,P,p,Fbar,aF,sigmaF,Ts,R)
% Predict over the previous interval, then update from h1 and h2.
% For an integrating disturbance model, pass aF=0 and sigmaF=sigmaD.
% At the first sample, use Ts = 0 to update the initial prior directly.

if Ts > 0
    [~,w] = ode45(@(t,w) predictionODE(t,w,u,p,Fbar,aF,sigmaF), ...
        [0 Ts],[xhat;P(:)]);
    xhat = w(end,1:6)';
    P = reshape(w(end,7:end),6,6);
end
P = (P + P')/2;
assert(all(isfinite(xhat)) && isreal(xhat) && all(xhat(1:4)>0), ...
    'P12:InvalidEKFState','Invalid predicted EKF state.');

% Measurement update (Lecture 6)
C = [diag(1./(p(12)*p(5:6))), zeros(2,4)];
yhat = FourTankSensors(xhat(1:4),p);
e = y - yhat;
Re = C*P*C' + R;
K = (P*C')/Re;

xhat = xhat + K*e;
I = eye(6)-K*C;
P = I*P*I' + K*R*K';  % Joseph covariance update
P = (P + P')/2;
assert(all(isfinite(xhat)) && isreal(xhat) && all(xhat(1:4)>0), ...
    'P12:InvalidEKFState','Invalid corrected EKF state.');
end

function wdot = predictionODE(t,w,u,p,Fbar,aF,sigmaF)
xhat = w(1:6);
P = reshape(w(7:end),6,6);
[f,G] = FourTankSDE(t,xhat,u,Fbar,aF,sigmaF,p,'ou');

% Use the Problem 5 Jacobian at the current estimated heights.
h = xhat(1:4)./(p(12)*p(5:8));  % all 4 heights for Jacobian
lambda = p(1:4)./p(5:8).*sqrt(p(11)./(2*h));

A4 = [
    -lambda(1), 0,          lambda(3),  0
     0,        -lambda(2),  0,          lambda(4)
     0,         0,         -lambda(3),  0
     0,         0,          0,         -lambda(4)
];

Bd = p(12)*[zeros(2,2);eye(2)];
A = [A4,Bd;zeros(2,4),-aF*eye(2)];

Pdot = A*P + P*A' + G*G';
wdot = [f;Pdot(:)];
end
