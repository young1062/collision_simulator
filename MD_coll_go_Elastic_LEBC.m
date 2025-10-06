% molecular dynamics code for 2 spatial dimensions
% proper functionality with LEBC requires m>=3
function structure=MD_coll_go_Elastic_LEBC(N,CollCount,sig,lam,sig2,mu,dens,m)
run_time=cputime();
global x y part_info coll_info tran_info tum_info cell t r TC BC LC RC
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% set number of spatial dimensions and box dimensions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% T_fin is time to simulate to
% N is number of particles
% sig controls initial velocity distribution, see line 61
% m^2 is number of cells to divide physical space into for MD sim.
% sig2 controls rotation of tumble
% lam controls frequency of tumbles
RC = 0; LC = 0; BC = 0; TC = 0; %set all wall crossing counters to 0
x=10; % length of box in x direction
y=10; % length of box in y direction
r=sqrt(dens*x*y/(N*pi)); %r is particle radius
t=0;
collisions = 0;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% calculate particle volume, part_vol, and disp volume fraction
    part_vol=N*pi*r^2;
    disp(['Disk radius is ' num2str(r)])
    disp(['Volume fraction is ' num2str(part_vol/(x*y))])
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% declare boundary conditions
%           periodic        =  1
%           hard collision  =  2 (removed from this version)
%           Lees-Edward    =  3
x_bound=1;
y_bound=3;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% define variables for all particle and event information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
for placeholder=1:1
% N is number of particles to simulate
part_info=zeros(N,5);  %part_info(j,:)=part_info(pos,vel,t_last_coll)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% allot memory for event trackers and cell head and linked list 
    cell.head=zeros(m^2,1); % head matrix for linked list in 2D
    cell.neighbors=zeros(m^2,9); % neighboring cells to check for colls
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % calculate cell neighbors assuming periodic or sheer conditions
    for j=1:m
        temp=[j*m (j-1)*m+1:j*m (j-1)*m+1];
        for k=1:m
            cell.neighbors((j-1)*m+k,1:3)=temp(k:k+2)-m+m^2*(j==1);
            cell.neighbors((j-1)*m+k,4:6)=temp(k:k+2);
            cell.neighbors((j-1)*m+k,7:9)=temp(k:k+2)+m-m^2*(j==m);
        end 
    end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % break cell neighbors if no periodicity in x-direction
    if x_bound == 2  % hard collision 
       for j=1:m:m^2-m+1
          cell.neighbors(j,1)=0;  
          cell.neighbors(j,4)=0; 
          cell.neighbors(j,7)=0;

       end
       for j=m:m:m^2
          cell.neighbors(j,3)=0;
          cell.neighbors(j,6)=0; 
          cell.neighbors(j,9)=0;
       end
    end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % break cell neighbors if no periodicity in y-direction
    if y_bound == 2   % hard collision 
       for j=1:m
          cell.neighbors(j,1:3)=0; 
       end
       for j=(m-1)*m+1:m^2
           cell.neighbors(j,7:9)=0;
       end
    end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
cell.link=zeros(N,1); % linked list for particle cell location
coll_info=zeros(N,3); % = (next collision time, collision partner, # colls)
tran_info=zeros(N,5); % = (next trans time, cell, cell trans into, ...
                          %hor. vel change at tran, vert. vel change a tran)
tum_info=zeros(N,2); % next tumble time, number of tumbles
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% generate information of cell shifts for periodic bc
    cell.xshift=zeros(m^2,m^2);
    cell.yshift=zeros(m^2,m^2);
    if x_bound == 1 || x_bound ==3
        cell.xshift(1:m:m^2-m+1,m:m:m^2)=x;
        cell.xshift(m:m:m^2,1:m:m^2-m+1)=-x;
    end
    if y_bound == 1 || y_bound == 3
        cell.yshift(1:m,m^2-m+1:m^2)=y;
        cell.yshift(m^2-m+1:m^2,1:m)=-y;
    end

% generate information for cell boundaries    
    cell.xmin=zeros(m^2,1); % x-coordinate of left edge of cell
    cell.xmax=zeros(m^2,1); % x-coordinate of right edge of cell
    cell.ymin=zeros(m^2,1); % y-coordinate of bottom edge of cell
    cell.ymax=zeros(m^2,1); % y-coordinate of top edge of cell
    for j=1:m^2
       cell.xmin(j)=(mod(j,m)-1)*x/m+x*(mod(j,m)==0);
       cell.xmax(j)=x/m*mod(j,m)+x*(mod(j,m)==0);
       cell.ymin(j)=floor((j-1)/m)*y/m;
       cell.ymax(j)=ceil(j/m)*y/m;
    end
    cell.xcenter = (cell.xmin+cell.xmax)/2;
    cell.ycenter = (cell.ymin+cell.ymax)/2;
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% assign initial conditions and populate linked list, event information
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% set initial particle positions to a grid
    dx=x/(ceil(sqrt(N)));
    dy=y/(ceil(sqrt(N)));
    for j=1:N
       part_info(j,1)=dx/2+mod(dx*(j-1),x); 
       part_info(j,2)=dy/2+dy*floor((j-1)/sqrt(N));
    end
%     part_info(j,1)=2;
% r=1;
% part_info(1,1:4) = [5,5,0,-1];
% part_info(2,1:3) = [9.1,0.9,1];
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% randomly assign initial velocities
part_info(:,3:4) = sig*randn(N,2); % set random intial vel. from N(0,sig^2)
% shift horz. and vert. mom. to 0 
part_info(:,3) = part_info(:,3) - sum(part_info(:,3))/N;
part_info(:,4) = part_info(:,4) - sum(part_info(:,4))/N;
if y_bound == 3 % overlay stationary horizontal velocity profile
   part_info(:,3) = part_info(:,3) + (mu/2)*(part_info(:,2) - y/2)*(2/y); 
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% randomly assign next tumble times from exponential distribution
% tum_info(:,1)=-lam*log(1-rand(N,1)); % exp(lam) timer
tum_info(:,1)=lam*rand(N,1); % uniform [0,lam] timer
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% populate head and linked list for cell location
    for j=1:N
       tran_info(j,2)=m*floor(part_info(j,2)*m/y)+ceil(part_info(j,1)*m/x);
       if cell.head(tran_info(j,2))==0
           cell.head(tran_info(j,2))=j;
       else
           cell.link(j)=cell.head(tran_info(j,2));
           cell.head(tran_info(j,2))=j;
       end
    end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% calculate next transfer time and collision time for each particle
for j=1:N
    collision_time(j)
    transfer_time(j)
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% find initial event time
for placeholder = 1:1
    [t_tum,tum]=min(tum_info(:,1));
    [t_tran,tran]=min(tran_info(:,1)); % time to next cell transfer
    [t_coll,coll]=min(coll_info(:,1)); % time to next collision
    if t_tran < t_coll && t_tran<t_tum
        particle1=tran;
        t=t_tran;
        event=1;
    elseif t_coll < t_tran && t_coll < t_tum
        particle1=coll;
        t=t_coll;
        event=2;
    else
        particle1=tum;
        t=t_tum;
        event=3;
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% store initial particle information and create event tracker
structure.part_info_init=part_info;
structure.event_track=horzcat([1:N]',part_info); %(part. #, pos, vel, time)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% run simulation until desired numer of collisions reached
while collisions<CollCount
    if event == 1 % next event is a cell transfer
        transfer(particle1);
        structure.event_track=vertcat(structure.event_track,...
            [particle1, part_info(particle1,:)]);
    elseif event == 2 % next event is a collision
        particle2=coll_info(particle1,2);
        collision(particle1,particle2);
        structure.event_track=vertcat(structure.event_track,...
            [particle1, part_info(particle1,:)]);
        structure.event_track=vertcat(structure.event_track,...
            [particle2, part_info(particle2,:)]);
        collisions = collisions+1;
    elseif event == 3;
        tumble(particle1)
        structure.event_track=vertcat(structure.event_track,...
            [particle1, part_info(particle1,:)]);
    end
   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
   % find time of next event 
    [t_tum,tum]=min(tum_info(:,1));
    [t_tran,tran]=min(tran_info(:,1)); % time to next cell transfer
    [t_coll,coll]=min(coll_info(:,1)); % time to next collision
    if t_tran < t_coll && t_tran<t_tum
        particle1=tran;
        t=t_tran;
        event=1;
    elseif t_coll < t_tran && t_coll < t_tum
        particle1=coll;
        t=t_coll;
        event=2;
    else
        particle1=tum;
        t=t_tum;
        event=3;
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% output relevant information 
for placeholder=1:1
    structure.cell=cell;
    structure.collision_count=sum(coll_info(:,3))/2;
    structure.transfer = tran_info;
    structure.coll_info = coll_info;
    structure.num_part=N;
    structure.T_fin=max(part_info(:,5));
    structure.r=r;
    structure.x=x;
    structure.y=y;
    structure.sig=sig;
    structure.run_time=cputime()-run_time;
    structure.m=m;
    structure.tum_info=tum_info;
    structure.sig2=sig2;
    structure.lamda=lam;
    structure.mu=mu;
    if x_bound == 1
        structure.x_bc='periodic';
    elseif x_bound == 2
        structure.x_bc='hard_collision';
    elseif x_bound == 3 
        structure.x_bc='Lees-Edwards';
    end
    if y_bound == 1
        structure.y_bc='periodic';
    elseif y_bound == 2
        structure.y_bc='hard_collision';
        structure.lower_wall_collisions=BC;
        structure.upper_wall_collisions=TC;
    elseif y_bound == 3 
        structure.y_bc='Lees-Edwards';
        structure.lower_wall_crossings=BC;
        structure.upper_wall_crossings=TC;
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% sub-functions for collisions, transfers, transfer time, and collision
% time calculation are contained below
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% apply coll. between two particles and determine the next event for each
    function collision(j,k) % update particle information after a collision
        % update collision counter for each particle
        coll_info(j,3)=coll_info(j,3)+1;
        coll_info(k,3)=coll_info(k,3)+1;
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % update positions of each particle
        part_info(j,1:2)=part_info(j,1:2)...
            +(t-part_info(j,5))*part_info(j,3:4);
        part_info(k,1:2)=part_info(k,1:2)...
            +(t-part_info(k,5))*part_info(k,3:4);
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % update event timer of each particle
        part_info(j,5)=t;
        part_info(k,5)=t;
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % apply collision rule
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        if tran_info(j,2) <= m && tran_info(k,2) > m*(m-1) 
            collision_LEBC(k,j)
        elseif tran_info(j,2) > m*(m-1) && tran_info(k,2) <= m
            collision_LEBC(j,k)
        else
            % find relative position and velocity vectors
            shift=[cell.xshift(tran_info(j,2),tran_info(k,2)),...
                cell.yshift(tran_info(j,2),tran_info(k,2))];
            % n = a row vector of relative position periodic BC
            n = (part_info(j,1:2)-part_info(k,1:2))+shift; 
            v1v2=part_info(j,3:4)-part_info(k,3:4); % row vec. of rel. vel.
            v1=part_info(j,3:4); v2=part_info(k,3:4);
            n = n/norm(n); % a unit row vector for relative position
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % elastic collision
            part_info(j,3:4)=part_info(j,3:4) - (v1v2*n')*n;
            part_info(k,3:4)=part_info(k,3:4) + (v1v2*n')*n;
        end
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % update event timers for particles j and k
        collision_time(j);
        collision_time(k);
        transfer_time(j);
        transfer_time(k);
        j_collc=find(coll_info(:,2)==j);
        k_collc=find(coll_info(:,2)==k);
        for n=1:length(j_collc)
            collision_time(j_collc(n))
        end
        for n=1:length(k_collc)
            collision_time(k_collc(n))
        end
    end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% LEBC collision
    function collision_LEBC(j,k)
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % particle j in upper layer, particle k in lower layer
        v1u = part_info(j,3:4); 
        v2u = part_info(k,3:4) + [mu,0];
        v1l = part_info(k,3:4); 
        v2l = part_info(j,3:4)- [mu,0];
        a = 1;
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % calculate change in velocity of particle j
        x1u = part_info(j,1:2); 
        x2u = part_info(k,1:2);
        x2u(1) = mod(x2u(1)+t*mu,x); % shift horz coord of k by mu*t
        x2u(2) = x2u(2) + y; % shift vert coor of k by +y
        nu = x1u-x2u; % find relative position
        if nu(1) > x/2
            nu(1) = nu(1) - x;
        elseif nu(1) < -x/2
            nu(1) = nu(1) + x;
        end
        nu = nu/norm(nu);
        part_info(j,3:4) = v1u - ((v1u-v2u)*nu')*nu; % update vel. disk j
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % calculate change in velocity of particle k
        x1l = part_info(k,1:2); 
        x2l = part_info(j,1:2);
        x2l(1) = mod(x2l(1)-t*mu,x); % shift horz coord of j by -mu*t
        x2l(2) = x2l(2) - y; % shift vert coor of j by -y
        nl = x1l-x2l; % find relative position
        if nl(1) > x/2
            nl(1) = nl(1) - x;
        elseif nl(1) < -x/2
            nl(1) = nl(1) + x;
        end
        nl = nl/norm(nl);
        part_info(k,3:4) = v1l - ((v1l-v2l)*nl')*nl; % update vel. disk k
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% collision time calculator
    function collision_time(j) % calculate next collision for a particle
        next_collision_time=Inf;
        next_collision_partner=0;
        temp=cell.neighbors(tran_info(j,2),...
            cell.neighbors(tran_info(j,2),:)>0);
        % if Lees-Edwards BC and cell is upper (lower) all lower (upper)
        % cells are added as neighbors
        if y_bound == 3 && tran_info(j,2)>m*(m-1)
%             temp = horzcat(1:m,temp);
            temp = unique([temp,1:m]);
        elseif y_bound == 3 && tran_info(j,2)<=m
%             temp = horzcat(m^2-m+1:m^2,temp);
            temp = unique([temp,m^2-m+1:m^2]);
        end
        for n=1:length(temp)
            test=cell.head(temp(n));
            if test == j 
                test=cell.link(test);
            end
            while test>0
               % if collision across upper/lower layer apply LEBC 
               if y_bound == 3 && tran_info(j,2) <= m && ...
                       tran_info(test,2) > m*(m-1) 
                    coll_time = LEBC_time(j,test);
               % if collision across upper/lower layer apply LEBC     
               elseif y_bound ==3 && tran_info(j,2) > m*(m-1) ...
                       && tran_info(test,2) <= m 
                    coll_time = LEBC_time(j,test);
               else % normal collision time calculation
                   %update part. j to current position
                   p1=part_info(j,1:4); p1(1:2)=p1(1:2)...
                       +(t-part_info(j,5))*p1(3:4); 
                   % update particle test to current position
                   p2=part_info(test,1:4); p2(1:2)=p2(1:2)...
                       +(t-part_info(test,5))*p2(3:4); 
                   v1v2=p1(3:4)-p2(3:4); % find relative vel.
                   %find relative pos.
                   r1r2=p1(1:2)-(p2(1:2)+...
                       [cell.xshift(tran_info(test,2),tran_info(j,2)),...
                       cell.yshift(tran_info(test,2),tran_info(j,2))]); 
                   % determine if disks are moving towards one another
                   if v1v2*r1r2'<0 
                       w2w1=t*(p2(3:4)-p1(3:4));
                       nv=norm(v1v2); nrw=norm(r1r2+w2w1); 
                       vrw=v1v2*(r1r2+w2w1)';
                       disc = vrw^2 - nv^2*(nrw^2-4*r^2);
                       if disc >= 0
                           t1=(-vrw - sqrt(disc))/nv^2;
                           t2=(-vrw + sqrt(disc))/nv^2;
                           coll_time=t1*(t1>=t) + t2*(t1<t);
                       else
                           coll_time=Inf;
                       end
                   else 
                       coll_time=Inf;
                   end 
                end
               if coll_time < next_collision_time 
                       next_collision_time=coll_time;
                       next_collision_partner=test;
               end
               test=cell.link(test);
               if test == j 
                   test=cell.link(test);
               end
            end
        end
        coll_info(j,1)=next_collision_time;
        coll_info(j,2)=next_collision_partner;
        if next_collision_partner~=0 && ...
                coll_info(next_collision_partner,1) > coll_info(j,1)
           coll_info(next_collision_partner,1)=coll_info(j,1);
           coll_info(next_collision_partner,2)=j;
        end
    end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% coll. time calculator for handling extra disk images resulting from LEBC
    function coll_time = LEBC_time(j,test)
           coll_time = Inf; % set coll_time to Infinity
           %update particle j to current position
           p1=part_info(j,1:4); p1(1:2)=p1(1:2)...
               +(t-part_info(j,5))*p1(3:4); 
            % update particle test to current position
           p2=part_info(test,1:4); p2(1:2)=p2(1:2)...
               +(t-part_info(test,5))*p2(3:4);
           % j in lower cell, test in upper layer shift vx of test
           if tran_info(j,2) <= m && tran_info(test,2) > m*(m-1) 
               % shift x of test - mu*t, y of test -Ly, vx of test -mu
               p2 = p2 +[-mu*t,-y,-mu,0]; 
               p2(1) = mod(p2(1),x);
           % j in upper cell, test in lower layer    
           elseif tran_info(j,2) > m*(m-1) && tran_info(test,2) <= m 
               % shift x of test +mu*t, y of test +Ly, vx of test +mu
               p2 = p2 + [mu*t, y, mu, 0]; 
               p2(1) = mod(p2(1),x);
           end
           v1v2=p1(3:4)-p2(3:4); % find relative velocity between the two
           % check left and right images of test for collisions too
           for shift = -2:1:2 
               r1r2=p1(1:2)-p2(1:2);
               % index of right, center, left images of test
               r1r2 = r1r2 + [shift*x,0]; 
               if v1v2*r1r2' < 0
                   w2w1=t*(p2(3:4)-p1(3:4));
                   nv=norm(v1v2); nrw=norm(r1r2+w2w1); 
                   vrw=v1v2*(r1r2+w2w1)';
                   disc = vrw^2 - nv^2*(nrw^2-4*r^2);   
                   if disc >=0
                       t1=(-vrw - sqrt(disc))/nv^2;
                       t2=(-vrw + sqrt(disc))/nv^2;
                       coll_time=min(coll_time,t1*(t1>=t) + t2*(t1<t));
                   end
               end
           end
    end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% tumble particle then update its event list
    function tumble(j)
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % update tumble counter
        tum_info(j,2)=tum_info(j,2)+1;
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % update position and event timer for disk
        part_info(j,1:2)=part_info(j,1:2)...
            +part_info(j,3:4)*(t-part_info(j,5));
        part_info(j,5)=t;
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % tumble particle to velocity from maxwellian dist
        part_info(j,3:4)=sig2*randn(1,2);
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % calculate time of next tumble
%         tum_info(j,1)= part_info(j,5)-lam*log(1-rand(1)); % exp. timer
        tum_info(j,1)= part_info(j,5)+lam*rand(1); % uniform timer
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % update collision and transfer timers
        collision_time(j);
        transfer_time(j);
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% transfer time calculator
    function transfer_time(j)
       %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
       % calculate horizontal exit time
       if part_info(j,3) > 0
           horz_exit_time = (cell.xmax(tran_info(j,2))-part_info(j,1)...
               -r*(cell.neighbors(tran_info(j,2),6)==0))/part_info(j,3);
           horz_cell = 1;
       elseif part_info(j,3) < 0
           horz_exit_time = (cell.xmin(tran_info(j,2))-part_info(j,1)...
               +r*(cell.neighbors(tran_info(j,2),4)==0))/part_info(j,3);
           horz_cell = -1;
       else
           horz_exit_time = Inf;
           horz_cell = 0;
       end
       %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
       % calculate vertical exit time
       if part_info(j,4) > 0
           vert_exit_time = (cell.ymax(tran_info(j,2))-part_info(j,2)...
               -r*(cell.neighbors(tran_info(j,2),8)==0))/part_info(j,4);
           vert_cell = 1;
       elseif part_info(j,4) < 0
           vert_exit_time = (cell.ymin(tran_info(j,2))-part_info(j,2)...
               +r*(cell.neighbors(tran_info(j,2),2)==0))/part_info(j,4);
           vert_cell = -1;
       else
           vert_exit_time = Inf;
           vert_cell = 0;
       end
       %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
       % detect corner transition
       if abs(vert_exit_time - horz_exit_time) < 1e-16 ||...
               isnan(vert_exit_time - horz_exit_time)==1 
           disp('Diagonal cell crossing detected!!!!')
           tran_info(j,1) = part_info(j,5)...
               +max(vert_exit_time,horz_exit_time);
           tran_info(j,3) = cell.neighbors(tran_info(j,2),...
               5+3*vert_cell+horz_cell);
           tran_info(j,4:5) = [1,1].*(1-2*(tran_info(j,3)==0));
       elseif vert_exit_time < horz_exit_time
           tran_info(j,1) = part_info(j,5)+vert_exit_time;
          if y_bound == 3 && tran_info(j,2)<=m && part_info(j,4)<0  
%                disp('Lower crossing detected')
             tran_info(j,3) = -1;
             tran_info(j,4:5) = [1,1];
          elseif y_bound == 3 && tran_info(j,2)>m*(m-1) && part_info(j,4)>0 
%                disp('Upper Crossing detected')
             tran_info(j,3) = -1;
             tran_info(j,4:5) = [1,1];
          else
             tran_info(j,3) = cell.neighbors(tran_info(j,2),5+3*vert_cell);
             tran_info(j,4:5) = [1,(1-2*(tran_info(j,3)==0))];
          end
       elseif horz_exit_time < vert_exit_time
          tran_info(j,1) = part_info(j,5)+horz_exit_time;
          tran_info(j,3) = cell.neighbors(tran_info(j,2),5+horz_cell);
          tran_info(j,4:5) = [(1-2*(tran_info(j,3)==0)),1];
       end
    end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 % transfer a particle to the next location and determine its next event 
    function transfer(j)
        if tran_info(j,3) == 0
            wall_collision(j)
        elseif tran_info(j,3) == -1;
            transfer_LEBC(j)
        else
           part_info(j,1:2) = part_info(j,1:2) ...
               + part_info(j,3:4)*(t-part_info(j,5));
           part_info(j,5) = t;
           %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
           % shift cells if boundary conditions are periodic or LE
           part_info(j,1)=part_info(j,1)...
               +cell.xshift(tran_info(j,2),tran_info(j,3)); 
           part_info(j,2)=part_info(j,2)...
               +cell.yshift(tran_info(j,2),tran_info(j,3));
        end
           %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
           %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
           % update cell and linked list
           prev = find(cell.link==j);
           [n,~]=size(prev);
           if n == 0 % particle j at top of list, i.e. in head
               cell.head(tran_info(j,2))=cell.link(j);
           elseif n == 1 % particle j not at top of list
               cell.link(prev)=cell.link(j);
           end
           cell.link(j)=cell.head(tran_info(j,3));
           cell.head(tran_info(j,3))=j;  
           tran_info(j,2)=tran_info(j,3);
           %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 
        
        collision_time(j)
        transfer_time(j)
    end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% transfer a particle experiencing LEBC 
    function transfer_LEBC(j)
       % update particle position and timer w/o horz position shift
       part_info(j,1:2) = part_info(j,1:2) ...
           + part_info(j,3:4)*(t-part_info(j,5));
       part_info(j,5) = t;
       % update velocity and add correct position shift from LEBC
       % exiting upper layer, entering lower layer
       if part_info(j,4) > 0 
        TC = TC + 1;
        part_info(j,3) = part_info(j,3) - mu; % decrease vx by mu
        part_info(j,1) = mod(part_info(j,1) - mu*t,x); %shift horz pos left
        part_info(j,2) = part_info(j,2) - y; % shift horz. pos. down y
       elseif part_info(j,4) < 0 % exit lower layer, enter upper layer
        BC = BC + 1;
        part_info(j,3) = part_info(j,3) + mu; % increase vx by mu
        part_info(j,1) = mod(part_info(j,1) + mu*t,x);%shift horz pos right
        part_info(j,2) = part_info(j,2) + y; % shift horizontal pos. up y
       end
       % update current cell information correctly
       % exiting upper layer, entering lower layer, moving right
       if part_info(j,4) > 0 && part_info(j,3) > 0 
           tran_info(j,3) = ceil(part_info(j,1)/(x/m)) ...
               + (part_info(j,1)==0);
       % exiting upper layer, entering lower layer, moving left
       elseif part_info(j,4) > 0 && part_info(j,3) <= 0 
           tran_info(j,3) = floor(part_info(j,1)/(x/m)) + 1 ;
       % exiting lower layer, entering upper layer, moving right    
       elseif part_info(j,4) < 0 && part_info(j,3) > 0 
           tran_info(j,3) = ceil(part_info(j,1)/(x/m)) ...
               + m*(m-1) + (part_info(j,1)==0);
       % exiting lower layer, entering upper layer, moving left
       elseif part_info(j,4) < 0 && part_info(j,3) <= 0 
           tran_info(j,3) = floor(part_info(j,1)/(x/m)) + m*(m-1) + 1;
       end
    end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
end