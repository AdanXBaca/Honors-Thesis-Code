function [u,x,p,how_many_iter] = SolveHJB(x_init,xf,T,dt,xC,r,w,d,WT,WF,sig,tau,kap,tol,max_iter)
% Computes optimal trajectories for a 4-agent mixed-dynamics formation
% (2 isotropic agents + 2 Dubins cars) via PDHG on the HJB conditions.
%
% State layout: x = [x1;y1; x2;y2; x3;y3;s3; x4;y4;s4]
%   Agents 1-2: isotropic (unit-speed omnidirectional).
%   Agents 3-4: Dubins cars with max angular speed w.
% Formation penalty enforces a square of side d, defined by:
%   P = (||x1-x2||^2 - 2d^2)^2 + (||x3-x4||^2 - 2d^2)^2
%       + ((x1-x2)'(x3-x4))^2 + ||x1+x2-x3-x4||^2
%
% Inputs:
%   x_init   - (10 x 1) stacked initial states
%   xf       - (8 x 1)  stacked goal positions (x,y only, no orientation)
%   T, dt    - time horizon and step size
%   xC, r    - obstacle centres (2xM) and radii (1xM); [] for none
%   w        - max angular speed for Dubins cars (rad / time-unit)
%   d        - desired formation side length
%   WT       - weight on time-to-goal (travel) penalty
%   WF       - weight on formation-maintenance penalty
%   sig, tau, kap - PDHG step sizes and extrapolation parameter
%   tol      - convergence tolerance
%   max_iter - maximum iterations
%
% Outputs:
%   u, x, p      - cost, state trajectory (10 x T+1), costate
%   how_many_iter - iterations to convergence
gd_rate = 0.05;

rng(112358);

dim = length(x_init);
t = 0:dt:T;
J = length(t);

x = [xf(1:6);0;xf(7:8);0] + 0.1*randn(dim,J);
x(:,round((J+1)/2):J) = x(:,round((J+1)/2):J) - [xf(1:6);0;xf(7:8);0]  + x_init;
x(:,J) = x_init;
p = 0.1*randn(size(x)); p(:,1) = 0;

A = 1;
B = 100;

x1 = x(1:2,:);
x2 = x(3:4,:);
x3 = x(5:7,:);
x4 = x(8:10,:);
z1 = x(1:2,:);
z2 = x(3:4,:);
z3 = x(5:7,:);
z4 = x(8:10,:);
p1 = p(1:2,:);
p2 = p(3:4,:);
p3 = p(5:7,:);
p4 = p(8:10,:);

O1 = zeros(1,J);
O2 = zeros(1,J);
O3 = zeros(1,J);
O4 = zeros(1,J);
gO1 = zeros(2,J);
gO2 = zeros(2,J);
gO3 = zeros(2,J);
gO4 = zeros(2,J);




for k = 1:max_iter
    x1_old = x1; p1_old = p1;
    x2_old = x2; p2_old = p2;
    x3_old = x3; p3_old = p3;
    x4_old = x4; p4_old = p4;
    


    for j = 2:J
        %resolve obs
        if isempty(r)
                O1(j) = 1;
                gO1(:,j) = [0;0];
                O2(j) = 1;
                gO2(:,j) = [0;0];
                O3(j) = 1;
                gO3(:,j) = [0;0];
                O4(j) = 1;
                gO4(:,j) = [0;0];
            else
                [D,m] = min((x1(1,j)-xC(1,:)).^2 + (x1(2,j)-xC(2,:)).^2-r.^2);
                O1(j) = 1/2 + (1/2)*tanh(B*D);
                gO1(:,j) = 2*B*sech(B*D)^2*(x1(:,j)-xC(:,m));
                [D,m] = min((x2(1,j)-xC(1,:)).^2 + (x2(2,j)-xC(2,:)).^2-r.^2);
                O2(j) = 1/2 + (1/2)*tanh(B*D);
                gO2(:,j) = 2*B*sech(B*D)^2*(x2(:,j)-xC(:,m));
                [D,m] = min((x3(1,j)-xC(1,:)).^2 + (x3(2,j)-xC(2,:)).^2-r.^2);
                O3(j) = 1/2 + (1/2)*tanh(B*D);
                gO3(:,j) = 2*B*sech(B*D)^2*(x3(1:2,j)-xC(:,m));
                [D,m] = min((x4(1,j)-xC(1,:)).^2 + (x4(2,j)-xC(2,:)).^2-r.^2);
                O4(j) = 1/2 + (1/2)*tanh(B*D);
                gO4(:,j) = 2*B*sech(B*D)^2*(x4(1:2,j)-xC(:,m));
        end

        b = p1(:,j) + sig*(z1(:,j)-z1(:,j-1));
        p1(:,j) = max(0,1-sig*dt*O1(j)/norm(b,2))*b;

        b = p2(:,j) + sig*(z2(:,j)-z2(:,j-1));
        p2(:,j) = max(0,1-sig*dt*O2(j)/norm(b,2))*b;

        g = [cos(x3(3,j));sin(x3(3,j))];
        b = p3(:,j) + sig*(z3(:,j)-z3(:,j-1));
        gtb = g'*b(1:2);
        p3(1:2,j) = (max(0,1-sig*dt*O3(j)/abs(gtb))-1)*gtb*g+b(1:2);
        p3(3,j) = max(0,1-w*dt*sig*O3(j)/abs(b(3)))*b(3);

        g = [cos(x4(3,j));sin(x4(3,j))];
        b = p4(:,j) + sig*(z4(:,j)-z4(:,j-1));
        gtb = g'*b(1:2);
        p4(1:2,j) = (max(0,1-sig*dt*O4(j)/abs(gtb))-1)*gtb*g+b(1:2);
        p4(3,j) = max(0,1-w*dt*sig*O4(j)/abs(b(3)))*b(3);
    end

    x1(:,1) = x1(:,1)+tau*p1(:,2);
    x2(:,1) = x2(:,1)+tau*p2(:,2);
    x3(:,1) = x3(:,1)+tau*p3(:,2);
    x4(:,1) = x4(:,1)+tau*p4(:,2);
    for j = 2:J-1
        L1 = norm(x1(:,j)-x2(:,j),2)^2 - 2*d^2;
        L2 = norm(x3(1:2,j)-x4(1:2,j),2)^2 - 2*d^2;
        Mp = x1(:,j) + x2(:,j) - (x3(1:2,j)+x4(1:2,j));
        Ip = (x1(:,j)-x2(:,j))'*(x3(1:2,j)-x4(1:2,j));
       
        gP1 =  4*L1*(x1(:,j)-x2(:,j)) + 2*Ip*(x3(1:2,j)-x4(1:2,j)) + 2*Mp;
        gP2 =  4*L1*(x2(:,j)-x1(:,j)) - 2*Ip*(x3(1:2,j)-x4(1:2,j)) + 2*Mp;
        gP3 =  4*L2*(x3(1:2,j)-x4(1:2,j)) + 2*Ip*(x1(:,j)-x2(:,j)) - 2*Mp; 
        gP4 =  4*L2*(x4(1:2,j)-x3(1:2,j)) - 2*Ip*(x1(:,j)-x2(:,j)) - 2*Mp; 
        gC1 = 2*A*exp(-A*norm(x1(:,j)-xf(1:2),2)^2)*(x1(:,j)-xf(1:2));
        gC2 = 2*A*exp(-A*norm(x2(:,j)-xf(3:4),2)^2)*(x2(:,j)-xf(3:4));
        gC3 = 2*A*exp(-A*norm(x3(1:2,j)-xf(5:6),2)^2)*(x3(1:2,j)-xf(5:6));
        gC4 = 2*A*exp(-A*norm(x4(1:2,j)-xf(7:8),2)^2)*(x4(1:2,j)-xf(7:8));

        XI = x1(:,j) - tau*(p1(:,j)-p1(:,j+1));
        x1(:,j) = x1(:,j) - gd_rate*(-dt*tau*(norm(p1(:,j),2)*gO1(:,j) - WT*gC1 - WF*gP1) + (x1(:,j)-XI));
        XI = x2(:,j) - tau*(p2(:,j)-p2(:,j+1));
        x2(:,j) = x2(:,j) - gd_rate*(-dt*tau*(norm(p2(:,j),2)*gO2(:,j) - WT*gC2 - WF*gP2) + (x2(:,j)-XI));
        
        XI = x3(:,j) - tau*(p3(:,j)-p3(:,j+1));
        g = [cos(x3(3,j));sin(x3(3,j))];
        gprime = [-sin(x3(3,j));cos(x3(3,j))];
        gtp = g'*p3(1:2,j); gptp = gprime'*p3(1:2,j);
        x3(1:2,j) = x3(1:2,j) - gd_rate*(-dt*tau*((abs(gtp)+w*abs(p3(3,j)))*gO3(:,j) - WT*gC3 - WF*gP3) + (x3(1:2,j)-XI(1:2)));
        x3(3,j) = x3(3,j) - gd_rate*(-dt*tau*(O3(j)*sign(gtp)*gptp) + x3(3,j) - XI(3));
        XI = x4(:,j) - tau*(p4(:,j)-p4(:,j+1));
        g = [cos(x4(3,j));sin(x4(3,j))];
        gprime = [-sin(x4(3,j));cos(x4(3,j))];
        gtp = g'*p4(1:2,j); gptp = gprime'*p4(1:2,j);
        x4(1:2,j) = x4(1:2,j) - gd_rate*(-dt*tau*((abs(gtp)+w*abs(p4(3,j)))*gO4(:,j) - WT*gC4 - WF*gP4) + (x4(1:2,j)-XI(1:2)));
        x4(3,j) = x4(3,j) - gd_rate*(-dt*tau*(O4(j)*sign(gtp)*gptp) + x4(3,j) - XI(3));
    end

    z1 =  x1 + kap*(x1-x1_old);
    z2 =  x2 + kap*(x2-x2_old);
    z3 =  x3 + kap*(x3-x3_old);
    z4 =  x4 + kap*(x4-x4_old);

    change1 = max(max(max(abs(x1-x1_old))), max(max(p1-p1_old)));
    change2 = max(max(max(abs(x2-x2_old))), max(max(p2-p2_old)));
    change3 = max(max(max(abs(x3-x3_old))), max(max(p3-p3_old)));
    change4 = max(max(max(abs(x4-x4_old))), max(max(p4-p4_old)));
    change = max([change1,change2,change3,change4]);
    if change < tol
        break
    end

    if mod(k,1000) == 0
        fprintf('Completed iteration %i. change = %.4e\n',k,change);
        if  k>=5000
            % A = A+100;
            % A = A+10;
            gd_rate = gd_rate*0.5;
        end
    end

end

x(1:2,:)  = x1;
x(3:4,:)  = x2;
x(5:7,:)  = x3;
x(8:10,:) = x4;
p(1:2,:)  = p1;
p(3:4,:)  = p2;
p(5:7,:)  = p3;
p(8:10,:) = p4; 
how_many_iter = k;
u = 0;
end

