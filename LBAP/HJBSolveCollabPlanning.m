function [u,x,p,howManyIter] = HJBSolveCollabPlanning(xs,xf,W,d,t,xC,r,sigma,tau,kappa,max_iter,gd_rate,tol)
% Computes optimal collaborative trajectories for N Dubins cars via a
% Primal-Dual Hybrid Gradient (PDHG) method applied to the Hamilton-
% Jacobi-Bellman optimality conditions.
%
% Each vehicle obeys Dubins-car kinematics:
%   x_dot = cos(theta),  y_dot = sin(theta),  theta_dot = u  (|u| <= W)
% The L1 control cost is H_i(p_i) = |g_i' p_xy| + W_i |p_theta| where
% g_i = [cos theta_i; sin theta_i] is the heading direction. Collision
% avoidance and obstacle repulsion enter as smooth tanh-based penalties.
%
% Inputs:
%   xs       - (3N x 1) stacked start states  [x; y; theta] per vehicle
%   xf       - (3N x 1) stacked goal  states  [x; y; theta] per vehicle
%   W        - (1 x N)  max angular speed per vehicle (rad / time-unit)
%   d        - scalar collision-avoidance radius
%   t        - uniform time grid (row vector); dt = t(2)-t(1)
%   xC       - (2 x M) obstacle centre coordinates; [] if no obstacles
%   r        - (1 x M) obstacle radii;              [] if no obstacles
%   sigma    - PDHG dual   step size
%   tau      - PDHG primal step size
%   kappa    - PDHG extrapolation parameter (0 = no extrapolation)
%   max_iter - maximum PDHG iterations
%   gd_rate  - initial gradient-descent step for the primal x-update
%   tol      - convergence tolerance on max pointwise change in (x, p)
%
% Outputs:
%   u           - optimal cost value
%   x           - (3N x T+1) optimal state trajectory (time runs backward)
%   p           - (3N x T+1) optimal costate (dual variable)
%   howManyIter - number of iterations until convergence

A = 5;
B = 100;
C = 100;

chi = @(x) 1-exp(-A*norm(x-xf)^2);
chix= @(x) 2*A*exp(-A*norm(x-xf)^2)*(x-xf);

dt = t(2)-t(1);
dim = length(xs);
N = length(t)-1;
numVehicles = round(dim/3);
x = zeros(dim,N+1);
% x = 2*(rand(dim,N+1)-1);
for i = 1:numVehicles
    l = (3*(i-1)+1):3*i;
    x(l,1:round(N/2)) = xf(l) + 0.1*(2*rand(3,round(N/2))-1);
    x(l,round(N/2)+1:N+1) = xs(l) + 0.1*(2*rand(3,N-round(N/2)+1)-1);
end
x(:,1) = xf;
x(:,N+1) = xs;
z=x;
p = 0.1*(2*rand(dim,N+1)-1);

O = ones(numVehicles,N+1);
gO = zeros(2,numVehicles,N+1);
V = ones(1,N+1);
gV = zeros(3*numVehicles,N+1);

xyINDS = setdiff(1:dim,3*(1:numVehicles));

change = 10; k =1;
while k <=max_iter && change > tol


    xold = x; pold = p;

    % V = ones(numVehicles,N+1);
    % for j = 2:N+1
    %     for i = 1:numVehicles
    %         for l = setdiff(1:numVehicles,i)
    %             V(i,j) = V(i,j) * (1/2 + (1/2)*tanh(C*(norm(x(xyINDS((2*(i-1)+1):2*i),j)-x(xyINDS((2*(l-1)+1):2*l),j))^2-d^2)));
    %         end
    %     end
    % end

    H = zeros(numVehicles,N+1);


    for j = 2:N+1

        V(j) = 1; gV(:,j) = zeros(3*numVehicles,1);
        for i = 1:numVehicles
            for l = i+1:numVehicles
                gVil = zeros(3*numVehicles,1);
                gVil((3*i-2):(3*i-1)) = C*sech(C*(norm(x((3*i-2):(3*i-1),j)-x((3*l-2):(3*l-1),j))^2-d^2))^2*(x((3*i-2):(3*i-1),j)-x((3*l-2):(3*l-1),j));
                gVil((3*l-2):(3*l-1)) = C*sech(C*(norm(x((3*i-2):(3*i-1),j)-x((3*l-2):(3*l-1),j))^2-d^2))^2*(x((3*l-2):(3*l-1),j)-x((3*i-2):(3*i-1),j));
                gV(:,j) = gV(:,j) + gVil/(1/2 + (1/2)*tanh(C*(norm(x((3*i-2):(3*i-1),j)-x((3*l-2):(3*l-1),j))^2-d^2)));

                V(j) = V(j)*(1/2 + (1/2)*tanh(C*(norm(x((3*i-2):(3*i-1),j)-x((3*l-2):(3*l-1),j))^2-d^2)));
            end
        end
        gV(:,j) = V(j)*gV(:,j);

        b = p(:,j) + sigma*(z(:,j)-z(:,j-1));

        
        for i = 1:numVehicles

            if isempty(r)
                O(i,j) = 1;
                gO(:,i,j) = [0;0];
            else
                [D,m] = min((x(3*i-2,j)-xC(1,:)).^2 + (x(3*i-1,j)-xC(2,:)).^2-r.^2);
                O(i,j) = 1/2 + (1/2)*tanh(B*D);
                gO(:,i,j) = B*sech(B*D)^2*(x((3*i-2):(3*i-1),j)-xC(:,m));
            end



            inds = xyINDS((2*(i-1)+1):2*i);
            g = [cos(x(3*i,j));sin(x(3*i,j))];
            p(inds,j) = (max(0,1-dt*sigma*O(i,j)*chi(x(:,j))*V(j)/abs(g'*b(inds)))-1)*(g'*b(inds))*g + b(inds);
            p(3*i,j) = max(0,1-dt*sigma*W(i)*O(i,j)*chi(x(:,j))*V(j)/abs(b(3*i)))*b(3*i);
            H(i,j) = abs(g'*p(inds,j))+W(i)*abs(p(3*i,j));
        end
    end

    for j = 2:N
        w = x(:,j) - tau*(p(:,j) - p(:,j+1));
        S = sum(O(:,j).*H(:,j));
        gradS = [];
        for i = 1:numVehicles
            g = [cos(x(3*i,j));sin(x(3*i,j))];
            dg = [-sin(x(3*i,j));cos(x(3*i,j))];
            gradS = [gradS;H(i,j)*gO(:,i,j);O(i,j)*sign(g'*p((3*i-2):(3*i-1),j))*(dg'*p((3*i-2):(3*i-1),j))];
        end

        x(:,j) = x(:,j) - gd_rate*(-dt*(chix(x(:,j)*(V(j)*S-1)) + chi(x(:,j))*(V(j)*gradS+S*gV(:,j))) + (1/tau)*(x(:,j)-w));
    end

    z = x + kappa*(x-xold);

    change = max(max(max(abs(x-xold))),max(max(abs(p-pold))));


    if mod(k,1000)==0
        fprintf("Iteration %i complete. Change = %.4e\n",k,change);
        if k >=2000
            gd_rate = 0.5*gd_rate;
            A = min(1000,A+50);
            chi = @(x) 1-exp(-A*norm(x-xf)^2);
            chix= @(x) 2*A*exp(-A*norm(x-xf)^2)*(x-xf);
        end
    end

    k=k+1;
end
howManyIter = k-1;
u=0;
for j = 2:N+1
    u = u + p(:,j)'*(x(:,j)-x(:,j-1)) - dt*chi(x(:,j))*(V(j)*sum(O(:,j).*H(:,j))-1);
end

end


