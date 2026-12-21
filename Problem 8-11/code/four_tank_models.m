function [m,p]=four_tank_models(model)
ny=2;
% The plant is always physical. Only the MPC's internal predictor changes.
p.Ts=4; p.dt=0.1; p.us=[300;300]; p.ds=[175;175];
p.a=1.2272; p.area=380.1327; p.g=981;              % density = 1 g/cm^3
p.Bc=[.6 0;0 .7;0 .3;.4 0]; p.Ec=[zeros(2);eye(2)];
qs=p.Bc*p.us+p.Ec*p.ds; qs(1:2)=qs(1:2)+qs(3:4);
p.hs=(qs/p.a).^2/(2*p.g);
k=p.a^2*p.g./(p.area*qs);                          % dq_i / dm_i
Ac=-diag(k); Ac(1,3)=k(3); Ac(2,4)=k(4);
M=[Ac p.Bc p.Ec;zeros(4,8)];
fine=expm(M*p.dt);
p.Af=fine(1:4,1:4); p.Bf=fine(1:4,5:6); p.Ef=fine(1:4,7:8);
if strcmp(model,'P5')
    % Report (75)-(77). Four mass deviations and two random-walk inflows.
    F=[Ac p.Ec;zeros(2,6)]; G=[zeros(4,2);17.5*sqrt(2/40)*eye(2)];
    V=expm(p.Ts*[F G*G';zeros(6) -F']);           % Van Loan covariance
    m.A=V(1:6,1:6); Q=V(1:6,7:12)*m.A';
    coarse=expm(M*p.Ts);
    m.B=[coarse(1:4,5:6);zeros(2)];
    m.C=[eye(ny,4)/p.area zeros(ny,2)];
else
    % Report (34). Six nonzero transfer paths, eight filter states.
    % Direct G11,G22,G32,G41 have one lag. G12 and G21 each use two in series.
    % Stochastic fits from TF_Parameters(1).xlsx, in seconds.
    tau=[146.3528608153 73.2597129266 156.8892250383 1.7842731022 ...
         249.9520181654 140.911580953 83.4849966788 78.7539420614];
    A=-diag(1./tau); A(3,2)=1/tau(3); A(5,4)=1/tau(5);
    B=zeros(8,2);
    B([1 4 8],1)=1./tau([1 4 8])'; B([2 6 7],2)=1./tau([2 6 7])';
    C=zeros(4,8);
    C(1,[1 3])=[.2024593915 .1055933428];
    C(2,[5 6])=[.1511636752 .2550914312];
    C(3,7)=.0605280889; C(4,8)=.0849847657;
    T=expm(p.Ts*[A B;zeros(2,10)]); Ae=T(1:8,1:8); Be=T(1:8,9:10);
    % One bias per measured level (Tanks 1 and 2).
    m.A=blkdiag(Ae,eye(ny)); m.B=[Be;zeros(ny,2)];
    m.C=[C(1:ny,:) eye(ny)]; Q=blkdiag(25^2*(Be*Be'),4*eye(ny));
end
m.Cz=m.C(1:2,:);                                   % only h1 and h2 are tracked
% Steady Kalman gain by iterating the prior covariance, R = I. No DARE toolbox.
P=zeros(size(m.A)); Q=(Q+Q')/2;
for j=1:5000
    K=(P*m.C')/(m.C*P*m.C'+eye(ny));
    Pnext=m.A*(P-K*m.C*P)*m.A'+Q;
    if norm(Pnext-P,'fro')<1e-12*max(1,norm(P,'fro'))
        m.K=K;
        return
    end
    P=(Pnext+Pnext')/2;
end
error('Stationary Kalman iteration did not converge.');
end
