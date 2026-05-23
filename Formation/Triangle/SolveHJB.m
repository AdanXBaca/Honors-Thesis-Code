function [u,x,p,how_many_iter] = SolveHJB(x_init,xf,T,dt,xC,r,d,W1,W2,sig,tau,kap,tol,max_iter)
% Computes optimal trajectories for 3 isotropic agents navigating to
% individual goals while maintaining an equilateral triangle formation,
% via PDHG on the HJB optimality conditions.
%
% The formation penalty enforces an equilateral triangle of side d:
%   P = (||x1-x2||^2 - d^2)^2 + (||x1-x3||^2 - d^2)^2 + (||x2-x3||^2 - d^2)^2
% Obstacle avoidance is handled by smooth tanh-based repulsion.
%
% Inputs:
%   x_init   - (6 x 1) stacked initial positions [x1;y1;x2;y2;x3;y3]
%   xf       - (6 x 1) stacked goal positions
%   T, dt    - time horizon and step size
%   xC, r    - obstacle centres (2xM) and radii (1xM); [] for none
%   d        - desired triangle side length
%   W1       - weight on time-to-goal (travel) penalty
%   W2       - weight on formation-maintenance penalty
%   sig, tau, kap - PDHG step sizes and extrapolation parameter
%   tol      - convergence tolerance
%   max_iter - maximum iterations
%
% Outputs:
%   u, x, p      - cost, state trajectory (6 x T+1), costate
%   how_many_iter - iterations to convergence
gd_rate = 0.1;

dim = length(x_init);
t = 0:dt:T;
J = length(t);

x = xf + 0.1*randn(dim,J);
x(:,round((J+1)/2):J) = x(:,round((J+1)/2):J) - xf + x_init;
x(:,J) = x_init;
p = 0.1*randn(size(x)); p(:,1) = 0;

v = @(x) 1;
gv = @(x) zeros(2,1);
% v=@(x) 1.5+sin(x(1))*sin(x(2));
% gv = @(x) [cos(x(1))*sin(x(2));sin(x(1))*cos(x(2))];

A = 1;
B = 100;

x1 = x(1:2,:);
x2 = x(3:4,:);
x3 = x(5:6,:);
z1 = x(1:2,:);
z2 = x(3:4,:);
z3 = x(5:6,:);
p1 = p(1:2,:);
p2 = p(3:4,:);
p3 = p(5:6,:);

O1 = zeros(1,J);
O2 = zeros(1,J);
O3 = zeros(1,J);
gO1 = zeros(2,J);
gO2 = zeros(2,J);
gO3 = zeros(2,J);




for k = 1:max_iter
    x1_old = x1; p1_old = p1;
    x2_old = x2; p2_old = p2;
    x3_old = x3; p3_old = p3;
    


    for j = 2:J
        %resolve obs
        if isempty(r)
                O1(j) = 1;
                gO1(:,j) = [0;0];
                O2(j) = 1;
                gO2(:,j) = [0;0];
                O3(j) = 1;
                gO3(:,j) = [0;0];
            else
                [D,m] = min((x1(1,j)-xC(1,:)).^2 + (x1(2,j)-xC(2,:)).^2-r.^2);
                O1(j) = 1/2 + (1/2)*tanh(B*D);
                gO1(:,j) = 2*B*sech(B*D)^2*(x1(:,j)-xC(:,m));
                [D,m] = min((x2(1,j)-xC(1,:)).^2 + (x2(2,j)-xC(2,:)).^2-r.^2);
                O2(j) = 1/2 + (1/2)*tanh(B*D);
                gO2(:,j) = 2*B*sech(B*D)^2*(x2(:,j)-xC(:,m));
                [D,m] = min((x3(1,j)-xC(1,:)).^2 + (x3(2,j)-xC(2,:)).^2-r.^2);
                O3(j) = 1/2 + (1/2)*tanh(B*D);
                gO3(:,j) = 2*B*sech(B*D)^2*(x3(:,j)-xC(:,m));
        end

        b = p1(:,j) + sig*(z1(:,j)-z1(:,j-1));
        p1(:,j) = max(0,1-sig*dt*O1(j)*v(x1(:,j))/norm(b,2))*b;
        b = p2(:,j) + sig*(z2(:,j)-z2(:,j-1));
        p2(:,j) = max(0,1-sig*dt*O2(j)*v(x2(:,j))/norm(b,2))*b;
        b = p3(:,j) + sig*(z3(:,j)-z3(:,j-1));
        p3(:,j) = max(0,1-sig*dt*O3(j)*v(x3(:,j))/norm(b,2))*b;
    end

    x1(:,1) = x1(:,1)+tau*p1(:,2);
    x2(:,1) = x2(:,1)+tau*p2(:,2);
    x3(:,1) = x3(:,1)+tau*p3(:,2);
    %x(:,1) = (x(:,1)+tau*p(:,2)+tau*xf)/(1+tau);
    for j = 2:J-1
        P = (norm(x1(:,j)-x2(:,j),2)^2 - d^2)^2+...
            (norm(x1(:,j)-x3(:,j),2)^2 - d^2)^2+...
            (norm(x2(:,j)-x3(:,j),2)^2 - d^2)^2;
       
        gP1 = 2*((norm(x1(:,j)-x2(:,j),2)^2 - d^2)*(x1(:,j)-x2(:,j)) + (norm(x1(:,j)-x3(:,j),2)^2 - d^2)*(x1(:,j)-x3(:,j)));
        gP2 = 2*((norm(x2(:,j)-x1(:,j),2)^2 - d^2)*(x2(:,j)-x1(:,j)) + (norm(x2(:,j)-x3(:,j),2)^2 - d^2)*(x2(:,j)-x3(:,j)));
        gP3 = 2*((norm(x3(:,j)-x1(:,j),2)^2 - d^2)*(x3(:,j)-x1(:,j)) + (norm(x3(:,j)-x2(:,j),2)^2 - d^2)*(x3(:,j)-x2(:,j)));
        gV = [norm(p1(:,j),2)*gv(x1(:,j));norm(p2(:,j),2)*gv(x2(:,j));norm(p3(:,j),2)*gv(x3(:,j))];
        gC1 = 2*A*exp(-A*norm(x1(:,j)-xf(1:2),2)^2)*(x1(:,j)-xf(1:2));
        gC2 = 2*A*exp(-A*norm(x2(:,j)-xf(3:4),2)^2)*(x2(:,j)-xf(3:4));
        gC3 = 2*A*exp(-A*norm(x3(:,j)-xf(5:6),2)^2)*(x3(:,j)-xf(5:6));
        XI = x1(:,j) - tau*(p1(:,j)-p1(:,j+1));
        x1(:,j) = x1(:,j) - gd_rate*(-dt*tau*(O1(j)*gV(1:2) + v(x1(:,j))*norm(p1(:,j),2)*gO1(:,j) - W1*gC1 - W2*gP1) + (x1(:,j)-XI));
        XI = x2(:,j) - tau*(p2(:,j)-p2(:,j+1));
        x2(:,j) = x2(:,j) - gd_rate*(-dt*tau*(O2(j)*gV(3:4) + v(x2(:,j))*norm(p2(:,j),2)*gO2(:,j) - W1*gC2 - W2*gP2) + (x2(:,j)-XI));
        XI = x3(:,j) - tau*(p3(:,j)-p3(:,j+1));
        x3(:,j) = x3(:,j) - gd_rate*(-dt*tau*(O3(j)*gV(5:6) + v(x3(:,j))*norm(p3(:,j),2)*gO3(:,j) - W1*gC3 - W2*gP3) + (x3(:,j)-XI));

    end

    z1 =  x1 + kap*(x1-x1_old);
    z2 =  x2 + kap*(x2-x2_old);
    z3 =  x3 + kap*(x3-x3_old);

    change1 = max(max(max(abs(x1-x1_old))), max(max(p1-p1_old)));
    change2 = max(max(max(abs(x2-x2_old))), max(max(p2-p2_old)));
    change3 = max(max(max(abs(x3-x3_old))), max(max(p3-p3_old)));
    change = max([change1,change2,change3]);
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

x(1:2,:) = x1;
x(3:4,:) = x2;
x(5:6,:) = x3;
p(1:2,:) = p1;
p(3:4,:) = p2;
p(5:6,:) = p3;

how_many_iter = k;
u = 0;
end

