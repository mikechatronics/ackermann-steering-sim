function ackermannSim()
% ACKERMANNSIM  Interactive Ackermann steering simulator.
%
%   >> ackermannSim
%
% Two models:
%   Kinematic : no tire slip. Bicycle kinematics from the virtual (centre)
%               steer angle; ICR lies on the rear axle line.
%   Dynamic   : 4-wheel (double-track) model with tire slip angles,
%               saturating tire forces (friction circle), load transfer,
%               drive layout (RWD/FWD/AWD), rolling resistance, drag.
%
% Ackermann geometry
%   For a virtual centre-wheel angle dc, rear-axle turn radius R = L/tan(dc).
%   Ideal (100 %) Ackermann:  inner = atan(L/(R - T/2)),  outer = atan(L/(R + T/2)),
%   i.e.  cot(outer) - cot(inner) = T/L.   Parallel steering is 0 %,
%   anti-Ackermann > 100 %.   Actual wheel angle = dc + A*(ideal - dc).
%   Toe-in adds a fixed offset to each front wheel.
%
% What to look for
%   * Dashed axle lines: with 100 % Ackermann they all meet at one point
%     (the ICR) in the kinematic model.
%   * Front-wheel slip angles at low speed show the scrub caused by wrong
%     Ackermann (large at big steer angles).
%   * Understeer gradient and tire saturation at higher speed (dynamic mode).
%
% Frames: x forward, y left, yaw positive CCW. Wheel order FL FR RL RR.
% Slip angle alpha = wheel heading - direction of wheel velocity.

% ----------------------------- constants --------------------------------
g = 9.81; v0 = 0.3; tauS = 0.05; rhoAir = 1.2;
dt = 1e-3; nSub = 30;                  % physics step, steps per frame (0.03 s)
names = {'FL','FR','RL','RR'};

PRE = struct('name',{'Passenger car','RC car','Rover (UGV)'}, ...
  'L',{2.6,0.30,1.0},'T',{1.5,0.20,0.8},'wf',{0.55,0.5,0.5},'h',{0.55,0.04,0.25}, ...
  'm',{1400,3,40},'kz',{1,1,1},'rw',{0.32,0.05,0.15},'speed',{15,2,3}, ...
  'ratio',{16,1,4},'dmax',{35,30,35},'mu',{0.9,1.0,0.7},'Cf',{8,6,6}, ...
  'CdA',{0.7,0.02,0.15},'crr',{0.012,0.03,0.05},'sw',{90,15,60});

S = struct('maneuver',1,'model',2,'sw',90,'ratio',16,'dmax',35,'ack',100,'toe',0,'speed',15, ...
           'preset',1,'L',2.6,'T',1.5,'wf',0.55,'h',0.55,'m',1400,'kz',1,'rw',0.32, ...
           'drive',1,'mu',0.9,'Cf',8,'CrCf',1,'crr',0.012,'CdA',0.7,'rho',0.5,'Fr',0.5);
S0 = S;

% ----------------------------- state ------------------------------------
Q = zeros(1,6);            % [X Y psi vx vy wz] at the CG
Vk = 0;                    % kinematic-mode speed
Nw = zeros(1,4);           % wheel loads
dcAct = 0; dW = zeros(1,4);% virtual steer angle, actual wheel steer angles
tsim = 0; frame = 0; running = true; uiReady = false;
lastFxb = zeros(1,4); lastFyb = zeros(1,4);
lastFxw = zeros(1,4); lastFyw = zeros(1,4); lastFym = ones(1,4);
alphaW = zeros(1,4); omW = zeros(1,4); liftFlag = false;
trail = zeros(0,2); hist = zeros(0,5);
G = struct(); sliders = struct(); popups = struct();
groupH = struct('steer',[],'vehicle',[],'tires',[]);

updateDerived();
resetState();

% ----------------------------- figure -----------------------------------
fig = figure('Name','Ackermann steering simulator','NumberTitle','off', ...
             'Position',[20 20 1500 840],'Color','w');

axW = axes('Parent',fig,'Position',[0.04 0.40 0.30 0.56]);
hold(axW,'on'); axis(axW,'equal'); box(axW,'on');
xlabel(axW,'X [m]'); ylabel(axW,'Y [m]'); title(axW,'World view (follows vehicle)');
hGrid  = plot(axW,nan,nan,'.','Color',[0.65 0.65 0.65],'MarkerSize',4);
hTrail = plot(axW,nan,nan,'-','Color',[0.1 0.4 0.8],'LineWidth',1.2);
hAx(1) = line('Parent',axW,'XData',nan,'YData',nan,'LineStyle','--','Color',[0.85 0.4 0.1]);
hAx(2) = line('Parent',axW,'XData',nan,'YData',nan,'LineStyle','--','Color',[0.85 0.4 0.1]);
hAx(3) = line('Parent',axW,'XData',nan,'YData',nan,'LineStyle','--','Color',[0.5 0.5 0.5]);
hBody  = patch('Parent',axW,'XData',[0 1 1 0],'YData',[0 0 1 1], ...
               'FaceColor',[0.85 0.9 1],'EdgeColor',[0.2 0.3 0.6],'LineWidth',1.5);
for pj = 1:4
    hWh(pj) = patch('Parent',axW,'XData',[0 1 1 0],'YData',[0 0 1 1], ...
                    'FaceColor',[0.2 0.2 0.2]); %#ok<AGROW>
end
hFor = quiver(axW,zeros(1,4),zeros(1,4),zeros(1,4),zeros(1,4),0, ...
              'Color',[.75 0 .75],'LineWidth',2,'MaxHeadSize',0.6);
hCG  = plot(axW,0,0,'o','MarkerSize',6,'MarkerFaceColor','w','MarkerEdgeColor','k');
hICR = plot(axW,nan,nan,'p','MarkerSize',16,'MarkerFaceColor','r','MarkerEdgeColor','k');
legend(axW,[hAx(1) hFor hICR],{'wheel axle lines','tire force on chassis','ICR (from velocity)'}, ...
       'Location','northeast','FontSize',7);

axA = axes('Parent',fig,'Position',[0.40 0.72 0.24 0.23]);
hold(axA,'on'); grid(axA,'on'); axis(axA,[0 50 0 50]);
xlabel(axA,'inner wheel angle [deg]'); ylabel(axA,'outer wheel angle [deg]');
title(axA,'Ackermann curve');
hAckId  = plot(axA,nan,nan,'k-','LineWidth',1.5);
hAckPar = plot(axA,nan,nan,'--','Color',[0.5 0.5 0.5]);
hAckAct = plot(axA,nan,nan,'b-','LineWidth',1.5);
hAckPt  = plot(axA,nan,nan,'ro','MarkerFaceColor','r');
legend(axA,[hAckId hAckPar hAckAct],{'ideal','parallel (0 %)','current setting'}, ...
       'Location','southeast','FontSize',7);

axH = axes('Parent',fig,'Position',[0.40 0.43 0.24 0.20]);
hold(axH,'on'); grid(axH,'on');
xlabel(axH,'time [s]'); ylabel(axH,'slip angle [deg]'); title(axH,'Tire slip angles');
hc = [0 .45 .74; .85 .33 .1; .47 .67 .19; .49 .18 .56];
for pj = 1:4
    hHist(pj) = plot(axH,nan,nan,'Color',hc(pj,:),'LineWidth',1.3); %#ok<AGROW>
end
legend(axH,names,'Location','northwest','FontSize',7,'Orientation','horizontal');

% ----------------------------- controls ---------------------------------
xR = 0.69; wR = 0.29;
btn = {'Reset',@(~,~) resetAll(); 'Pause',@(~,~) togglePause(); 'Centre',@(~,~) centreSteer()};
for pk = 1:size(btn,1)
    hBtn(pk) = uicontrol(fig,'Style','pushbutton','Units','normalized', ...
        'Position',[xR+(pk-1)*0.1 0.92 0.095 0.04],'String',btn{pk,1}, ...
        'FontSize',9,'Callback',btn{pk,2}); %#ok<AGROW>
end
gnames = {'steer','vehicle','tires'}; glabels = {'Steering','Vehicle','Tires & drive'};
for pk = 1:3
    hGrp(pk) = uicontrol(fig,'Style','pushbutton','Units','normalized', ...
        'Position',[xR+(pk-1)*0.1 0.86 0.098 0.04],'String',glabels{pk}, ...
        'FontSize',9,'Callback',@(~,~) showGroup(gnames{pk})); %#ok<AGROW>
end

mkPopup('steer','maneuver','Maneuver',{'Manual (hold steering angle)','Step steer (after 1 s)','Sine steer (0.25 Hz)'},1);
mkPopup('steer','model','Model',{'Kinematic (no slip)','Dynamic (tire slip)'},2);
mkSlider('steer','sw',   'Steering wheel angle [deg] (amplitude)',-720,720,'%+.0f',3);
mkSlider('steer','ratio','Steering ratio  (wheel : road)',        1,30,'%.1f',4);
mkSlider('steer','dmax', 'Max inner road-wheel angle [deg]',      10,60,'%.0f',5);
mkSlider('steer','ack',  'Ackermann percentage [%]',              0,150,'%.0f',6);
mkSlider('steer','toe',  'Front toe-in [deg]',                    -3,3,'%+.2f',7);
mkSlider('steer','speed','Target speed [m/s]',                    0,30,'%.1f',8);

mkPopup('vehicle','preset','Preset (loads values)',{PRE.name},1);
mkSlider('vehicle','L', 'Wheelbase  L  [m]',            0.2,4,'%.2f',2);
mkSlider('vehicle','T', 'Track width  T  [m]',          0.15,2.2,'%.2f',3);
mkSlider('vehicle','wf','Front weight fraction',        0.3,0.7,'%.2f',4);
mkSlider('vehicle','h', 'CG height  h  [m]',            0.03,1.2,'%.2f',5);
mkSlider('vehicle','m', 'Mass  [kg]',                   1,3000,'%.0f',6);
mkSlider('vehicle','kz','Yaw inertia factor',           0.5,2,'%.2f',7);
mkSlider('vehicle','rw','Wheel radius  [m]',            0.03,0.5,'%.3f',8);

mkPopup('tires','drive','Drive layout',{'RWD','FWD','AWD'},1);
mkSlider('tires','mu',  'Tire friction  mu',               0.1,1.5,'%.2f',2);
mkSlider('tires','Cf',  'Front cornering coeff Cf [1/rad]',2,20,'%.1f',3);
mkSlider('tires','CrCf','Rear / front cornering ratio',    0.4,2,'%.2f',4);
mkSlider('tires','crr', 'Rolling resistance coeff',        0,0.1,'%.3f',5);
mkSlider('tires','CdA', 'Aero drag  Cd*A  [m^2]',          0,2,'%.2f',6);
mkSlider('tires','rho', 'Front share of lateral load xfer',0,1,'%.2f',7);
mkSlider('tires','Fr',  'Max drive force / weight',        0.1,1,'%.2f',8);

hTab = uitable('Parent',fig,'Units','normalized','Position',[0.04 0.03 0.60 0.28], ...
    'ColumnName',{'Wheel','steer [deg]','slip [deg]','w [rad/s]','rpm','N [N]','Fy [N]','Fx [N]'}, ...
    'RowName',[],'ColumnWidth',{55,90,85,85,65,75,75,75},'FontSize',11);
hSum = uicontrol(fig,'Style','text','Units','normalized','Position',[xR 0.02 wR 0.30], ...
    'HorizontalAlignment','left','BackgroundColor','w','FontName','FixedWidth','FontSize',8);

uiReady = true;
updateAckCurve();
showGroup('steer');
set(fig,'CloseRequestFcn',@(~,~) closeAll());
tm = timer('ExecutionMode','fixedSpacing','Period',0.03,'BusyMode','drop', ...
           'TimerFcn',@(~,~) tick());
updateSteer(0.03); wheelKin(); drawAll(); updateTable();
start(tm);

% ======================= nested helper functions =======================
    function y = slotY(k)
        y = 0.78 - (k-1)*0.056;
    end

    function updateDerived()
        G.lr = S.wf*S.L;  G.lf = S.L - G.lr;
        G.xr = [G.lf G.lf -G.lr -G.lr];                 % relative to CG
        G.yr = [S.T/2 -S.T/2 S.T/2 -S.T/2];
        G.W  = S.m*g;
        G.Iz = S.kz*S.m*(S.L^2 + S.T^2)/12;
        G.Nstatic = G.W*[G.lr G.lr G.lf G.lf]/(2*S.L);
        G.Cc = S.Cf*[1 1 S.CrCf S.CrCf];
        switch S.drive
            case 1, G.dr = [0 0 0.5 0.5];
            case 2, G.dr = [0.5 0.5 0 0];
            otherwise, G.dr = [0.25 0.25 0.25 0.25];
        end
        G.dcMax = limitDc(1.5);
        G.Rmin  = S.L/tan(max(G.dcMax,1e-3));
        if uiReady, updateAckCurve(); end
    end

    function din = innerAngle(a)
        if a < 1e-9, din = 0; return; end
        A = S.ack/100;  R = S.L/tan(a);
        din = a + A*(atan2(S.L, R - S.T/2) - a);
    end

    function dc = limitDc(dcCmd)                        % keep inner wheel <= dmax
        dmx = deg2rad(S.dmax); sgn = sign(dcCmd); a = min(abs(dcCmd),1.5);
        if innerAngle(a) > dmx
            lo = 0; hi = a;
            for it = 1:30
                mid = (lo+hi)/2;
                if innerAngle(mid) > dmx, hi = mid; else, lo = mid; end
            end
            a = lo;
        end
        dc = sgn*a;
    end

    function [dL,dR] = wheelAngles(dc)
        A = S.ack/100;
        if abs(dc) < 1e-9
            din = 0; dout = 0;
        else
            R = S.L/tan(abs(dc));
            din  = abs(dc) + A*(atan2(S.L, R - S.T/2) - abs(dc));
            dout = abs(dc) + A*(atan2(S.L, R + S.T/2) - abs(dc));
        end
        if dc >= 0, dL = din; dR = dout; else, dL = -dout; dR = -din; end
        t = deg2rad(S.toe);
        dL = dL - t;  dR = dR + t;                      % toe-in
    end

    function updateSteer(dtf)
        switch S.maneuver
            case 1, swc = S.sw;
            case 2, swc = S.sw*(tsim > 1);
            otherwise, swc = S.sw*sin(2*pi*0.25*tsim);
        end
        dcCmd = limitDc(deg2rad(swc/S.ratio));
        dcAct = dcAct + (dcCmd - dcAct)*(1 - exp(-dtf/0.08));   % steering actuator lag
        [dL,dR] = wheelAngles(dcAct);
        dW = [dL dR 0 0];
    end

    function stepKin(dt)
        amax = 0.5*g;
        Vk = Vk + dt*max(min(2*(S.speed - Vk), amax), -amax);
        b  = atan(G.lr/S.L*tan(dcAct));
        Q(4) = Vk*cos(b); Q(5) = Vk*sin(b); Q(6) = Vk*cos(b)*tan(dcAct)/S.L;
        c = cos(Q(3)); sn = sin(Q(3));
        Q(1) = Q(1) + dt*(Q(4)*c - Q(5)*sn);
        Q(2) = Q(2) + dt*(Q(4)*sn + Q(5)*c);
        Q(3) = Q(3) + dt*Q(6);
        SFy = S.m*Vk*Q(6);                              % steady lateral force for load transfer
        loadTransfer(dt, 0, SFy);
        lastFxb = zeros(1,4); lastFyb = zeros(1,4);
    end

    function stepDyn(dt)
        vx = Q(4); vy = Q(5); wz = Q(6);
        u = vx - wz*G.yr;  v = vy + wz*G.xr;            % wheel-centre velocity (body frame)
        along = cos(dW).*u + sin(dW).*v;
        lat   = -sin(dW).*u + cos(dW).*v;
        al = -atan(lat./(abs(along) + v0));             % slip angle
        Fmax = S.Fr*G.W;
        Fd = max(min(2*S.m*(S.speed - vx), Fmax), -Fmax);
        Fxw = Fd*G.dr - S.crr*Nw.*tanh(along/0.1);
        lim = S.mu*Nw;
        Fxw = max(min(Fxw, 0.95*lim), -0.95*lim);
        Fym = sqrt(max(lim.^2 - Fxw.^2, (0.05*lim).^2));
        Fyw = Fym.*tanh(G.Cc.*Nw.*al./max(Fym,1e-9));
        Fxb = Fxw.*cos(dW) - Fyw.*sin(dW);
        Fyb = Fxw.*sin(dW) + Fyw.*cos(dW);
        V  = hypot(vx,vy);
        ax = (sum(Fxb) - 0.5*rhoAir*S.CdA*V*vx)/S.m + wz*vy;
        ay = (sum(Fyb) - 0.5*rhoAir*S.CdA*V*vy)/S.m - wz*vx;
        aw = sum(G.xr.*Fyb - G.yr.*Fxb)/G.Iz;
        loadTransfer(dt, sum(Fxb), sum(Fyb));
        c = cos(Q(3)); sn = sin(Q(3));
        Q(1) = Q(1) + dt*(vx*c - vy*sn);
        Q(2) = Q(2) + dt*(vx*sn + vy*c);
        Q(3) = Q(3) + dt*wz;
        Q(4) = vx + dt*ax;  Q(5) = vy + dt*ay;  Q(6) = wz + dt*aw;
        Vk = hypot(Q(4),Q(5));
        lastFxb = Fxb; lastFyb = Fyb; lastFxw = Fxw; lastFyw = Fyw; lastFym = Fym;
    end

    function loadTransfer(dt, SFx, SFy)
        Nf = (-S.h*SFx + G.W*G.lr)/S.L;  Nr = G.W - Nf;
        Tl = -S.h*SFy/S.T;
        Nt = [Nf/2 + S.rho*Tl, Nf/2 - S.rho*Tl, Nr/2 + (1-S.rho)*Tl, Nr/2 - (1-S.rho)*Tl];
        liftFlag = min(Nt) <= 0;
        Nw = Nw + dt*(max(Nt,0) - Nw)/tauS;
    end

    function wheelKin()
        u = Q(4) - Q(6)*G.yr;  v = Q(5) + Q(6)*G.xr;
        along = cos(dW).*u + sin(dW).*v;
        lat   = -sin(dW).*u + cos(dW).*v;
        alphaW = -atan2(lat, abs(along) + 0.02);
        omW = along/S.rw;
    end

    function tick()
        if ~ishandle(fig) || ~running, return; end
        dtf = nSub*dt;
        updateSteer(dtf);
        for kk2 = 1:nSub
            if S.model == 1, stepKin(dt); else, stepDyn(dt); end
        end
        if any(~isfinite([Q Nw])), resetState(); return; end
        tsim = tsim + dtf; frame = frame + 1;
        wheelKin();
        trail = [trail; Q(1) Q(2)]; %#ok<AGROW>
        if size(trail,1) > 4000, trail = trail(end-3999:end,:); end
        hist = [hist; tsim rad2deg(alphaW)]; %#ok<AGROW>
        if size(hist,1) > 400, hist = hist(end-399:end,:); end
        drawAll();
        if mod(frame,5) == 0, updateTable(); end
    end

    function [wx,wy] = toWorld(px,py)
        c = cos(Q(3)); sn = sin(Q(3));
        wx = Q(1) + c*px - sn*py;
        wy = Q(2) + sn*px + c*py;
    end

    function drawAll()
        L = S.L; rw = S.rw; ww = 0.6*rw; half = max(3*L, 0.8);
        % body + wheels
        ov = 0.2*L;
        [bx,by] = toWorld([-G.lr-ov G.lf+ov G.lf+ov -G.lr-ov], 0.45*S.T*[-1 -1 1 1]);
        set(hBody,'XData',bx,'YData',by);
        rx = [-rw rw rw -rw]; ry = [-ww/2 -ww/2 ww/2 ww/2];
        for j = 1:4
            cdw = cos(dW(j)); sdw = sin(dW(j));
            [wx,wy] = toWorld(G.xr(j) + cdw*rx - sdw*ry, G.yr(j) + sdw*rx + cdw*ry);
            set(hWh(j),'XData',wx,'YData',wy);
        end
        % axle lines (meet at the ICR when Ackermann is right)
        ext = 14*L;
        for j = 1:2
            dr = [-sin(dW(j)) cos(dW(j))];
            [ex,ey] = toWorld(G.xr(j) + ext*[-dr(1) dr(1)], G.yr(j) + ext*[-dr(2) dr(2)]);
            set(hAx(j),'XData',ex,'YData',ey);
        end
        [ex,ey] = toWorld(-G.lr*[1 1], ext*[-1 1]);
        set(hAx(3),'XData',ex,'YData',ey);
        % ICR from actual velocity
        vx = Q(4); vy = Q(5); wz = Q(6);
        if abs(wz) > 1e-3 && hypot(vx,vy) > 0.05
            [ix,iy] = toWorld(-vy/wz, vx/wz);
            set(hICR,'XData',ix,'YData',iy);
        else
            set(hICR,'XData',nan,'YData',nan);
        end
        % tire forces
        c = cos(Q(3)); sn = sin(Q(3)); sf = 0.35*L/(S.m*g/4);
        [fx0,fy0] = toWorld(G.xr,G.yr);
        set(hFor,'XData',fx0,'YData',fy0,'UData',(c*lastFxb - sn*lastFyb)*sf, ...
                 'VData',(sn*lastFxb + c*lastFyb)*sf);
        set(hCG,'XData',Q(1),'YData',Q(2));
        % camera + grid
        set(axW,'XLim',Q(1)+[-half half],'YLim',Q(2)+[-half half]);
        gs = 2^round(log2(max(L,0.1)));
        gx = gs*(floor((Q(1)-half)/gs):ceil((Q(1)+half)/gs));
        gy = gs*(floor((Q(2)-half)/gs):ceil((Q(2)+half)/gs));
        [GX,GY] = meshgrid(gx,gy);
        set(hGrid,'XData',GX(:),'YData',GY(:));
        set(hTrail,'XData',trail(:,1),'YData',trail(:,2));
        % Ackermann marker
        if dcAct >= 0, din = dW(1); dout = dW(2); else, din = -dW(2); dout = -dW(1); end
        set(hAckPt,'XData',rad2deg(abs(din)),'YData',rad2deg(abs(dout)));
        % slip history
        for j = 1:4, set(hHist(j),'XData',hist(:,1),'YData',hist(:,1+j)); end
        set(axH,'XLim',[max(0,tsim-12) max(12,tsim)]);
        drawnow limitrate;
    end

    function updateAckCurve()
        dca = linspace(0,1.2,160);
        din = zeros(size(dca)); dout = din;
        A = S.ack/100;
        for k = 2:numel(dca)
            R = S.L/tan(dca(k));
            din(k)  = dca(k) + A*(atan2(S.L,R - S.T/2) - dca(k));
            dout(k) = dca(k) + A*(atan2(S.L,R + S.T/2) - dca(k));
        end
        di = linspace(0,deg2rad(60),160);
        dideal = atan2(sin(di), cos(di) + (S.T/S.L)*sin(di));
        set(hAckId, 'XData',rad2deg(di),'YData',rad2deg(dideal));
        set(hAckPar,'XData',rad2deg(di),'YData',rad2deg(di));
        set(hAckAct,'XData',rad2deg(din),'YData',rad2deg(dout));
        axis(axA,[0 60 0 60]);
    end

    function updateTable()
        if ~ishandle(fig), return; end
        rows = cell(4,8);
        for j = 1:4
            rows(j,:) = {names{j}, sprintf('%+.2f',rad2deg(dW(j))), sprintf('%+.2f',rad2deg(alphaW(j))), ...
                sprintf('%+.2f',omW(j)), sprintf('%+.0f',omW(j)*30/pi), sprintf('%.0f',Nw(j)), ...
                sprintf('%+.0f',lastFyw(j)), sprintf('%+.0f',lastFxw(j))};
        end
        set(hTab,'Data',rows);
        vx = Q(4); vy = Q(5); wz = Q(6); V = hypot(vx,vy);
        if dcAct >= 0, din = abs(dW(1)); dout = abs(dW(2)); else, din = abs(dW(2)); dout = abs(dW(1)); end
        doutIdeal = atan2(sin(din), cos(din) + (S.T/S.L)*sin(din));
        ay = V*wz;
        ln = {};
        if S.model == 1, ln{end+1} = 'Model: kinematic (no tire slip)';
        else, ln{end+1} = 'Model: dynamic (tire slip, load transfer)'; end
        ln{end+1} = sprintf('Virtual wheel angle   %+.2f deg', rad2deg(dcAct));
        ln{end+1} = sprintf('Inner / outer wheel   %.2f / %.2f deg', rad2deg(din), rad2deg(dout));
        ln{end+1} = sprintf('Ideal outer for inner %.2f deg  (error %+.2f)', rad2deg(doutIdeal), rad2deg(dout-doutIdeal));
        if abs(dcAct) > 1e-3
            ln{end+1} = sprintf('Rear-axle turn radius (geometry) %.2f m', S.L/tan(abs(dcAct)));
        end
        if abs(wz) > 1e-3
            ln{end+1} = sprintf('Actual path radius  V/wz  %.2f m', V/abs(wz));
        end
        ln{end+1} = sprintf('Min turn radius at max steer %.2f m', G.Rmin);
        ln{end+1} = sprintf('Speed %.2f m/s (%.1f km/h)', V, V*3.6);
        ln{end+1} = sprintf('Lateral accel %.2f g   yaw rate %+.1f deg/s', ay/g, rad2deg(wz));
        if V > 0.1, ln{end+1} = sprintf('Body slip angle %+.2f deg', rad2deg(atan2(vy,vx))); end
        if S.model == 2 && abs(ay) > 0.05*g && V > 1
            ln{end+1} = sprintf('Understeer gradient %+.2f deg/g (+ under, - over)', ...
                rad2deg(dcAct - S.L*wz/V)/(ay/g));
        end
        ssf = S.T/(2*S.h);
        ln{end+1} = sprintf('Rollover threshold %.2f g  | tire limit %.2f g', ssf, S.mu);
        if S.model == 2
            if any(abs(lastFyw(1:2)) >= 0.95*lastFym(1:2)), ln{end+1} = '!! FRONT TIRES SATURATED (understeer)'; end
            if any(abs(lastFyw(3:4)) >= 0.95*lastFym(3:4)), ln{end+1} = '!! REAR TIRES SATURATED (oversteer risk)'; end
        end
        if liftFlag, ln{end+1} = '!! WHEEL LIFT-OFF / ROLLOVER RISK'; end
        set(hSum,'String',ln);
    end

    function mkSlider(group,key,label,lo,hi,fmt,slot)
        y = slotY(slot);
        t1 = uicontrol(fig,'Style','text','Units','normalized', ...
            'Position',[xR y+0.027 0.22 0.025],'String',label, ...
            'HorizontalAlignment','left','BackgroundColor','w');
        vt = uicontrol(fig,'Style','text','Units','normalized', ...
            'Position',[xR+0.22 y+0.027 0.07 0.025],'String',sprintf(fmt,S.(key)), ...
            'HorizontalAlignment','right','BackgroundColor','w');
        sl = uicontrol(fig,'Style','slider','Units','normalized', ...
            'Position',[xR y wR 0.025],'Min',lo,'Max',hi,'Value',S.(key), ...
            'Callback',@(src,~) onSlide(key,src,vt,fmt));
        sliders.(key) = struct('sl',sl,'vt',vt,'fmt',fmt);
        groupH.(group) = [groupH.(group) t1 vt sl];
    end

    function mkPopup(group,key,label,strs,slot)
        y = slotY(slot);
        t1 = uicontrol(fig,'Style','text','Units','normalized', ...
            'Position',[xR y+0.027 wR 0.025],'String',label, ...
            'HorizontalAlignment','left','BackgroundColor','w');
        pp = uicontrol(fig,'Style','popupmenu','Units','normalized', ...
            'Position',[xR y wR 0.03],'String',strs,'Value',S.(key), ...
            'Callback',@(src,~) onPopup(key,src));
        popups.(key) = pp;
        groupH.(group) = [groupH.(group) t1 pp];
    end

    function showGroup(name)
        f = fieldnames(groupH);
        for gi = 1:numel(f)
            if strcmp(f{gi},name), vis = 'on'; else, vis = 'off'; end
            set(groupH.(f{gi}),'Visible',vis);
        end
        for gi = 1:3
            if strcmp(gnames{gi},name), set(hGrp(gi),'FontWeight','bold');
            else, set(hGrp(gi),'FontWeight','normal'); end
        end
    end

    function onSlide(key,src,vt,fmt)
        S.(key) = get(src,'Value');
        set(vt,'String',sprintf(fmt,S.(key)));
        updateDerived();
    end

    function onPopup(key,src)
        S.(key) = get(src,'Value');
        switch key
            case 'preset'
                applyPreset(S.preset);
            case 'model'
                if S.model == 1, Vk = hypot(Q(4),Q(5)); end
            case 'maneuver'
                tsim = 0;
            otherwise
                updateDerived();
        end
    end

    function applyPreset(k)
        p = PRE(k);
        f = {'L','T','wf','h','m','kz','rw','speed','ratio','dmax','mu','Cf','CdA','crr','sw'};
        for fi = 1:numel(f), S.(f{fi}) = p.(f{fi}); end
        updateDerived(); syncControls(); resetState();
    end

    function syncControls()
        f = fieldnames(sliders);
        for si = 1:numel(f)
            s = sliders.(f{si});
            set(s.sl,'Value',min(max(S.(f{si}),get(s.sl,'Min')),get(s.sl,'Max')));
            set(s.vt,'String',sprintf(s.fmt,S.(f{si})));
        end
        f = fieldnames(popups);
        for si = 1:numel(f), set(popups.(f{si}),'Value',S.(f{si})); end
    end

    function centreSteer()
        S.sw = 0; syncControls();
    end

    function resetState()
        Q = zeros(1,6); Q(4) = S.speed; Vk = S.speed;
        Nw = G.Nstatic; dcAct = 0; dW = zeros(1,4); tsim = 0;
        lastFxb = zeros(1,4); lastFyb = zeros(1,4);
        lastFxw = zeros(1,4); lastFyw = zeros(1,4); lastFym = ones(1,4);
        alphaW = zeros(1,4); omW = zeros(1,4); liftFlag = false;
        trail = zeros(0,2); hist = zeros(0,5);
    end

    function resetAll()
        S = S0; updateDerived(); syncControls(); resetState();
    end

    function togglePause()
        running = ~running;
        if running, set(hBtn(2),'String','Pause'); else, set(hBtn(2),'String','Resume'); end
        updateTable();
    end

    function closeAll()
        try, stop(tm); delete(tm); catch, end
        delete(fig);
    end
end
