function el = keplerian_egg_main(a,b,fpre)
% Perform the calculation and graphics generation for "The Keplarian Egg"
% paper submission.


set(0,'DefaultFigureWindowStyle','docked')
warning off all;

if nargin == 0
    a = 1;
    b = .5;
    ec = sqrt(1-b.^2./a.^2);
elseif nargin == 1 || isempty(b)
    % given as eccentricity normalized to a=1
    ec = a;
    b = sqrt(1-ec.*ec);
    a = ones(size(b));
end

if nargin < 3
    fpre = fullfile(string(pwd),"images_"+...
        string(numel(a)))+string(filesep);
    if ~exist(fpre,'dir')
        mkdir(fpre);
    end
end

T = table();
metrics = table();
for bi = 1:numel(b)
    el = Ellipse(a(bi),b(bi),eye(4,4));

    idx = 2700;
    idx = 2222; % -.35
    idx = 2778; % +.35

    xf1 = [el.c;0;1];           % Focus 1
    %xf2 = [-el.c;0;1];          % Focus 2
    %xz = [0;0;1];               % Center

    % The orbital conic in perifocal coords as a homogeneous
    % matrix
    O = diag([1/el.a/el.a,1/el.b/el.b,-1]);

    % The auxilliary circle in perifocal coords as a homogeneous
    % matrix
    A = diag([1/el.a/el.a, 1/el.a/el.a,-1]);

    % Explicitly compute mean, true, and eccentric anomalies
    % for this eccentricity over one period.  Each column is
    % time synced, so the ma(i) corresponds with t(i) and
    % ea(i), etc.  These will be used for generating our
    % formulas for our polynomials, as well as providing for
    % our error checks.
    ma =(-pi+2*pi/5000):2*pi/5000:pi;
    ea = ma2ea(el.e,ma);
    tic
    ta = ma2ta(el.e,ma,'iterative');
    toc1 = toc;  % Timing test for standard methods

    % The points along the Auxiliary circle as a function of mean
    % anomaly in time.
    Ama =[el.a.*cos(ma);
        el.a.*sin(ma);
        zeros(1,numel(ma));
        ones(1,numel(ma))];

    % The points along the Auxiliary circle as a function of
    % eccentric anomaly in time.
    Aea =[el.a.*cos(ea);
        el.a.*sin(ea);
        zeros(1,numel(ea));
        ones(1,numel(ea))];

    % Unit circles directions
    Uta = [cos(ta);sin(ta)]; Uta(3,:) = 0;
    Uma = [cos(ma);sin(ma)]; Uma(3,:) = 0;
    %Uea = [cos(ea);sin(ea)]; Uea(3,:) = 0;

    % Convert from true anomaly to position along the orbit.
    Xta = zeros(4,numel(ta));
    % Caluclate the radius
    r = el.a*(1-el.e.^2) ./ (1+el.e*cos(ta));
    % Need to remember to offset to focus (el.c)
    Xta(1,:) = r .* cos(ta) + el.c;
    Xta(2,:) = r .* sin(ta);
    Xta(4,:) = 1;

    Xma = zeros(4,numel(ma));
    for i = 1:numel(ma)
        Xma([1,2,4],i) = intersectQuadricAndLine(O,...
            [0;0;1],Uma(:,i),'real','positive');
    end

    %Compute the point where the mean anomaly vector and the
    %true (correct) anomaly vector intersect. We will use this
    %to build our coefficients.
    lm = crossMatrix([0;0;1],[0;0;1]+Uma); %lines for mean anomaly
    lxt = crossMatrix(xf1,xf1+Uta); %lines for (correct) true anomaly
    xt = crossMatrix(lm,lxt);  % Intersection Point (correct)
    xt(3,xt(3,:)==0) = 1;
    xt = xt ./ xt(3,:);     % Normalize projective term

    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Numerically solving the quartic coefficients and
    % parameterization function.
    [coeffs, p, cost, Axt] = el.get_ma2ta_coeffs();
    tic
    [ta_ans, ta_res, t_res, ri] = ...
        ma2ta_direct_formII(el.e,ma,coeffs(:,end));
    toc2 = toc;

    % Compute the component 3x3 conic matrices that make up the
    % quartic equation x'*Q1*x*x'*Q2*x := 0
    MQ1 = [p(1) p(4) p(5); p(4) p(2) p(6); p(5) p(6) p(3)];
    MQ2 = [p(7) p(10) p(11); p(10) p(8) p(12); p(11) p(12) p(9)];

    % Points on the conics
    X_MQ1 = plotConic(MQ1);
    X_MQ2 = plotConic(MQ2);

    % Radius along true anomaly ray to body for each equation.
    %r = el.a.*(1-el.e.^2)./(1+el.e.*cos(ta_res));

    % Tabulate the coefficient values for this eccentricity
    % into a table for record-keeping
    pstrs = ["A","B","C","D","E","F","H","I","J","K","L","M"];
    cstrs = ["c04","c13","c03","c22","c12","c02","c31",...
        "c21","c11","c01","c40","c30","c20","c10","c00"];
    t = array2table(coeffs(:,end)',"VariableNames",cstrs);
    p = array2table(p(:)',"VariableNames",pstrs);
    T = [T;t p];

    % Doing a double check here against the numerically
    % computed ta's
    rms_err = sqrt(mean((ta_ans - ta).^2))

    % Compute the the eccentric anomaly for the computed
    % true anomaly
    ea_res = atan2(sqrt(1-el.e.^2).*sin(ta_ans),el.e + cos(ta_res));
    ea_ans = atan2(sqrt(1-el.e.^2).*sin(ta_ans),el.e + cos(ta_ans));

    % and finally the computed mean anomaly from the eccentric
    % anomaly
    ma_ans = ea_res - el.e.*sin(ea_res);
    ma_res = ea_res - el.e.*sin(ea_res);

    rep_err_direct = sqrt(mean((ma_res-ma).^2))

    % Compute the the eccentric anomaly for the computed
    % true anomaly
    ea_it = atan2(sqrt(1-el.e.^2).*sin(ta),el.e + cos(ta));

    % and finally the computed mean anomaly from the eccentric
    % anomaly
    ma_it = ea_it - el.e.*sin(ea_it);
    rep_err_iter = sqrt(mean((ma_it-ma).^2))

    m = table();
    m.Eccentricity = el.e;
    m.Rms_err = rms_err;
    m.Time_Iterative = toc1;
    m.Rms_err_iter = rep_err_iter;
    m.Time_Direct = toc2;
    m.Rms_err_direct = rep_err_direct;
    metrics = [metrics; m];


    % Parameterized solution for Px for each equation.
    Px_res = (t_res.*cos(ma));
    % Parameterized solution for Py for each equation.
    Py_res = (t_res.*sin(ma));
    % Parameterized solution for Px for each equation.
    Px_ans = (ta_ans.*cos(ta));
    % Parameterized solution for Py for each equation.
    Py_ans = (ta_ans.*sin(ta));

    % Egg point P in normalized center-referenced frame (a = 1, C = [0,0], F = [e,0])
    %    Using sin(nu - M) instead of tan(nu) - tan(M) avoids 90-deg singularities.
    M_wrap = mod(ma,2*pi);
    denom = sin(ta_ans - M_wrap);

    % For our selected solution
    s = el.e .* sin(ta_ans) ./ denom;
    Px_ans = s .* cos(M_wrap);
    Py_ans = s .* sin(M_wrap);
    k = abs(denom) < 1e-12;
    % Analytical L'Hopital limit at periapsis (M = 0) and apoapsis (M = pi)
    nu_dot = sqrt(1.0 - el.e.^2) ./ (1.0 - el.e .* cos(ea_ans(k))).^2;
    Px_ans(k) = el.e .* nu_dot ./ (nu_dot - 1.0);
    Py_ans(k) = 0.0;

    % For all four possible solutions
    denom = sin(ta_res - M_wrap);
    s = el.e .* sin(ta_res) ./ denom;
    Px_res = s .* cos(M_wrap);
    Py_res = s .* sin(M_wrap);
    k = abs(denom) < 1e-12;
    % Analytical L'Hopital limit at periapsis (M = 0) and apoapsis (M = pi)
    nu_dot = sqrt(1.0 - el.e.^2) ./ (1.0 - el.e .* cos(ea_res(k))).^2;
    Px_res(k) = el.e .* nu_dot ./ (nu_dot - 1.0);
    Py_res(k) = 0.0;

    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Show the response of the numerical solution over the xy
    % field
    dx = -2:.001:2;
    dy =  -1.5:.001:1.5;
    %x_lims = xlim([min(dx(:)),max(dx(:))]-el.c);
    %y_lims = ylim([min(dy(:)),max(dy(:))]);
    x_lims = [-1.84 .64];
    y_lims = [-1.5, 1.5];
    [mx,my] = meshgrid(dx,dy);
    mxt = [mx(:),my(:),]'; mxt(3,:)=1; % As homogeneous coords

    % Evaluate the powers
    Axt3 = Axt(mxt(1,:),mxt(2,:))';

    % Multiply by full coefficients and sum
    imxt = coeffs(:,end)' * Axt3;

    % Reshape to 2D image
    imxt = reshape(imxt,size(mx));

    tanLines = O*Xta([1 2 4],:);

    M = makehgtform('zrotate',-ma(idx));
    M = M([1 2 4],[1 2 4]);
    M2 = makehgtform('translate',[el.c 0 0]);
    M2 = M2([1 2 4],[1 2 4]);
    tform = M2*M;
    imxt2 = reshape(quarticEval(mxt,...
        tform*O*pinv(tform),...
        conicDual(tform*O*pinv(tform))),size(mx));

    l_polar = O*xt;
    l_tangent_xta = O*Xta([1 2 4],:);
    l_tangent_xma = O*Xma([1 2 4],:);
    l_tangent_ama = A*Ama([1 2 4],:);
    pt_pole_ea = crossMatrix(l_polar,lxt);
    pt_pole_ea = pt_pole_ea./pt_pole_ea(end,:);

    % Intersect the quadric of the ellipse
    % with the line from the focus at each true anomaly angle.
    B1 = zeros(3,numel(ta_ans));
    B2 = zeros(3,numel(ta_ans));
    Uta_ans = [cos(ta_ans);sin(ta_ans)]; Uta_ans(3,:) = 0;
    F = [el.c; 0; 1];
    for i = 1:size(B1,2)
        B2(:,i) = intersectQuadricAndLine(O,...
            F,Uta_ans(:,i),'real','positive');
        B1(:,i) = intersectQuadricAndLine(O,...
            F,Uta_ans(:,i),'real','negative');
    end
    %the cross_ratio(P,H;B1,B2) := -1
    % In practice we don't actually get -1 due to numerical
    % issues.
    H = pt_pole_ea;
    P = [Px_ans;Py_ans]; P(3,:) = 1;
    [P2, H2, B12, B22, ell2, E2, ta_ans2] = ...
        keplerian_egg_points(el.e, ma,1.0,'center',ea_ans);
    cr = crossRatio(B1(:,idx),P(:,idx),B2(:,idx),H(:,idx))
    cr2 = crossRatio(B12(:,idx),P2(:,idx),B22(:,idx),H2(:,idx))

    pt_tangent_xta = paramPointsOnLine(l_tangent_xta(:,idx),...
        [-10,10],'2D');
    pt_polar = paramPointsOnLine(l_polar(:,idx),...
        [-10,10],'2D');
    pt_tangent_xma = paramPointsOnLine(l_tangent_xma(:,idx),...
        [-10,10],'2D');
    pt_tangent_ama = paramPointsOnLine(l_tangent_ama(:,idx),...
        [-10,10],'2D');

    fs = 12;
    fox = -.1;
    foy = 0;


    figure(1);
    set(gcf,'WindowStyle','docked');
    imagesc(dx-el.c,dy,log10(abs(imxt))); colorbar;
    hold on;
    plot(pt_tangent_xta(1,:)-el.c,pt_tangent_xta(2,:),'m:',...
        'DisplayName','Tangent Line to Orbital Conic');
    plot(pt_polar(1,:)-el.c,pt_polar(2,:),'r:',...
        'DisplayName','Polar Line to P wrt Orbital Conic');
    plot(pt_tangent_xma(1,:)-el.c,pt_tangent_xma(2,:),'k:',...
        'DisplayName','Tangent of Mean Anomaly To Orbit');
    plot(pt_tangent_ama(1,:)-el.c,pt_tangent_xma(2,:),'k:',...
        'DisplayName','Tangent of Mean Anomaly To Auxiliary');
    % Mean anomaly
    plot([0, Ama(1,idx)]-el.c,[0,Ama(2,idx)],'k',...
        'DisplayName','Mean Anomaly Line');
    hold on;
    % Eccentric anomaly and auxiliary circle
    plot(Aea(1,:)-el.c,Aea(2,:),'b--',...
        'DisplayName','Auxiliary Circle');
    plot([0, Aea(1,idx)]-el.c,[0,Aea(2,idx)],'b',...
        'DisplayName','Eccentric Anomaly Line');
    % Orbiting body, true anomaly and orbit
    plot(Xta(1,:)-el.c,Xta(2,:),'r--',...
        'DisplayName','Orbital Path');
    plot([el.c, Xta(1,idx)]-el.c,[0,Xta(2,idx)],'r',...
        'DisplayName','True Anomaly Line');
    plot(Xta(1,idx)-el.c,Xta(2,idx),'or','MarkerSize',10,...
        'MarkerFaceColor','r','MarkerEdgeColor','r',...
        'DisplayName','Orbiting Body');
    text(Xta(1,idx)-el.c+fox,foy+Xta(2,idx),"B",'FontSize',fs);
    % Keplerian Egg and Intersection Point
    plot(xt(1,:)-el.c,xt(2,:),'k--',...
        'DisplayName','Keplerian Egg');
    plot(Px_res(ri(idx),idx)-el.c,Py_res(ri(idx),idx),...
        'ok','MarkerSize',10,...
        'MarkerFaceColor','k','MarkerEdgeColor','k',...
        'DisplayName','Intersection Point');
    text(Px_res(ri(idx),idx)-el.c+fox,foy+Py_res(ri(idx),idx),"P",'FontSize',fs);
    for ki = 1:size(Px_res,1)
        lstr = "Quartic Solution Root " +string(ki);
        plot(Px_res(ki,idx)-el.c,Py_res(ki,idx),...
            'ok','MarkerSize',15,...
            'DisplayName', lstr);
        %plot(Px_res(ki,:)-el.c,Py_res(ki,:),':');
    end
    hold off;
    grid on;
    grid minor;
    axis xy;
    xlim(x_lims);
    ylim(y_lims);
    %ylim([-1.5, 1.5]);
    view([0,90]);
    title(sprintf('Keplerian Egg, e=%.3f, M=%.3f, rms\\_err=%.3f',...
        el.e,ma(idx),rms_err));
    xlabel('Perifocal X');
    ylabel('Perifocal Y');
    drawnow;

    % Do some plotting
    figure(2);
    set(gcf,'WindowStyle','docked');
    % Mean anomaly
    plot([0, Ama(1,idx)]-el.c,[0,Ama(2,idx)],'k',...
        'DisplayName','Mean Anomaly Line');
    hold on;
    % Eccentric anomaly and auxiliary circle
    plot(Aea(1,:)-el.c,Aea(2,:),'b--',...
        'DisplayName','Auxiliary Circle');
    plot([0, Aea(1,idx)]-el.c,[0,Aea(2,idx)],'b',...
        'DisplayName','Eccentric Anomaly Line');
    % Orbiting body, true anomaly and orbit
    plot(Xta(1,:)-el.c,Xta(2,:),'r--',...
        'DisplayName','Orbital Path');
    plot([el.c, Xta(1,idx)]-el.c,[0,Xta(2,idx)],'r',...
        'DisplayName','True Anomaly Line');
    plot(Xta(1,idx)-el.c,Xta(2,idx),'or','MarkerSize',10,...
        'MarkerFaceColor','r','MarkerEdgeColor','r',...
        'DisplayName','Orbiting Body');
    text(Xta(1,idx)-el.c+fox,foy+Xta(2,idx),"B",'FontSize',fs);
    % Keplerian Egg and Intersection Point
    plot(xt(1,:)-el.c,xt(2,:),'k--',...
        'DisplayName','Keplerian Egg');
    plot(Px_res(ri(idx),idx)-el.c,Py_res(ri(idx),idx),...
        'ok','MarkerSize',10,...
        'MarkerFaceColor','k','MarkerEdgeColor','k',...
        'DisplayName','Intersection Point');
    text(Px_res(ri(idx),idx)-el.c+fox,foy+Py_res(ri(idx),idx),"P",'FontSize',fs);
    hold off;
    grid on;
    grid minor;
    axis normal;
    ax = gca;
    ax.Color = 'w';
    view([0,90]);
    xlim(x_lims);
    ylim(y_lims);
    xlabel('Perifocal X');
    ylabel('Perifocal Y');
    legend("Location","NorthWest");
    title(sprintf("Geometry of 'Keplerian Egg' e=%.3f, " + ...
        "M=%.3f, err=%.3f",el.e,ma(idx),rms_err));
    drawnow;

    if ~isempty(fpre)
        fn = fpre + string(sprintf('geometric construction e%.3f M%.3f.png',...
            el.e,ma(idx)));
        saveas(gcf,fn);
    end

    figure(3);
    set(gcf,'WindowStyle','docked');
    % Mean anomaly
    plot([0, Ama(1,idx)]-el.c,[0,Ama(2,idx)],'k',...
        'DisplayName','Mean Anomaly Line');
    hold on;
    % Eccentric anomaly and auxiliary circle
    plot(Aea(1,:)-el.c,Aea(2,:),'b--',...
        'DisplayName','Auxiliary Circle');
    plot([0, Aea(1,idx)]-el.c,[0,Aea(2,idx)],'b',...
        'DisplayName','Eccentric Anomaly Line');
    % Orbiting body, true anomaly and orbit
    plot(Xta(1,:)-el.c,Xta(2,:),'r--',...
        'DisplayName','Orbital Path');
    plot([el.c, Xta(1,idx)]-el.c,[0,Xta(2,idx)],'r',...
        'DisplayName','True Anomaly Line');
    plot(Xta(1,idx)-el.c,Xta(2,idx),'or','MarkerSize',10,...
        'MarkerFaceColor','r','MarkerEdgeColor','r',...
        'DisplayName','Orbiting Body');
    text(Xta(1,idx)-el.c+fox,foy+Xta(2,idx),"B",'FontSize',fs);
    % Keplerian Egg and Intersection Point
    plot(xt(1,:)-el.c,xt(2,:),'k--',...
        'DisplayName','Keplerian Egg');
    plot(Px_res(ri(idx),idx)-el.c,Py_res(ri(idx),idx),...
        'ok','MarkerSize',10,...
        'MarkerFaceColor','k','MarkerEdgeColor','k',...
        'DisplayName','Intersection Point');
    text(Px_res(ri(idx),idx)-el.c+fox,foy+Py_res(ri(idx),idx),"P",'FontSize',fs);
    for ki = 1:size(Px_res,1)
        lstr = "Quartic Solution Root " +string(ki);
        plot(Px_res(ki,idx)-el.c,Py_res(ki,idx),...
            'ok','MarkerSize',15,...
            'DisplayName', lstr);
        %plot(Px_res(ki,:)-el.c,Py_res(ki,:),':');
    end
    hold off;
    grid on;
    grid minor;
    axis xy;
    axis normal;
    ax = gca;
    ax.Color = 'w';
    view([0,90]);
    xlim(x_lims);
    ylim(y_lims);
    xlabel('Perifocal X');
    ylabel('Perifocal Y');
    legend("Location","NorthWest");
    title(sprintf("Geometry of 'Keplerian Egg' e=%.3f, " + ...
        "M=%.3f, err=%.3f",el.e,ma(idx),rms_err));
    drawnow;
    if ~isempty(fpre)
        fn = fpre + string(sprintf('geometric construction with solution e%.3f M%.3f.png',...
            el.e,ma(idx)));
        saveas(gcf,fn);
    end

    figure(4);
    set(gcf,'WindowStyle','docked');
    % Computed function
    imagesc(dx-el.c,dy,log10(abs(imxt))); colorbar;
    hold on;

    % Mean anomaly
    plot([0, Ama(1,idx)]-el.c,[0,Ama(2,idx)],'k',...
        'DisplayName','Mean Anomaly Line');

    % Eccentric anomaly and auxiliary circle
    plot(Aea(1,:)-el.c,Aea(2,:),'b--',...
        'DisplayName','Auxiliary Circle');
    plot([0, Aea(1,idx)]-el.c,[0,Aea(2,idx)],'b',...
        'DisplayName','Eccentric Anomaly Line');
    %plot(Aea(1,idx)-el.c,Aea(2,idx),'ob','MarkerSize',10,...
    %    'MarkerFaceColor','b','MarkerEdgeColor','b');
    %text(Aea(1,idx)-el.c,Aea(2,idx),"A");

    % Orbiting body, true anomaly and orbit
    plot(Xta(1,:)-el.c,Xta(2,:),'r--',...
        'DisplayName','Orbital Path');
    plot([el.c, Xta(1,idx)]-el.c,[0,Xta(2,idx)],'r',...
        'DisplayName','True Anomaly Line');
    plot(Xta(1,idx)-el.c,Xta(2,idx),'or','MarkerSize',10,...
        'MarkerFaceColor','r','MarkerEdgeColor','r',...
        'DisplayName','Orbiting Body');
    text(Xta(1,idx)-el.c+fox,foy+Xta(2,idx),"B",'FontSize',fs);

    % Keplerian Egg and Intersection Point
    plot(xt(1,:)-el.c,xt(2,:),'k--',...
        'DisplayName','Keplerian Egg');
    plot(Px_res(ri(idx),idx)-el.c,Py_res(ri(idx),idx),...
        'ok','MarkerSize',10,...
        'MarkerFaceColor','k','MarkerEdgeColor','k',...
        'DisplayName','Intersection Point');
    text(Px_res(ri(idx),idx)-el.c+fox,foy+Py_res(ri(idx),idx),"P",'FontSize',fs);

    hold off;
    grid on;
    grid minor;
    axis xy;
    xlim([min(dx(:)),max(dx(:))]-el.c);
    ylim([min(dy(:)),max(dy(:))]);
    xlim(x_lims);
    ylim(y_lims);
    view([0,90]);
    title(sprintf('Keplerian Egg, e=%.3f, M=%.3f, rms\\_err=%.3f',...
        el.e,ma(idx),rms_err));
    xlabel('Perifocal X');
    ylabel('Perifocal Y');
    drawnow;

    if ~isempty(fpre)
        fn = fpre + string(sprintf('quartic curve e%.3f M%.3f.png',...
            el.e,ma(idx)));
        saveas(gcf,fn);
    end

    figure(5);
    idxt = idx;
    for idx = idx

        pt_tangent_xta = paramPointsOnLine(l_tangent_xta(:,idx),...
            [-10,10],'2D');
        pt_polar = paramPointsOnLine(l_polar(:,idx),...
            [-10,10],'2D');
        pt_tangent_xma = paramPointsOnLine(l_tangent_xma(:,idx),...
            [-10,10],'2D');
        pt_tangent_ama = paramPointsOnLine(l_tangent_ama(:,idx),...
            [-10,10],'2D');

        set(gcf,'WindowStyle','docked');
        imagesc(dx-el.c,dy,log10(abs(imxt))); colorbar;
        hold on;
        % Mean anomaly
        plot([0, Ama(1,idx)]-el.c,[0,Ama(2,idx)],'k',...
            'DisplayName','Mean Anomaly Line');
        % Eccentric anomaly and auxiliary circle
        plot(Aea(1,:)-el.c,Aea(2,:),'b--',...
            'DisplayName','Auxiliary Circle');
        plot([0, Aea(1,idx)]-el.c,[0,Aea(2,idx)],'b',...
            'DisplayName','Eccentric Anomaly Line');
        % Orbiting body, true anomaly and orbit
        plot(Xta(1,:)-el.c,Xta(2,:),'r--',...
            'DisplayName','Orbital Path');
        plot([el.c, Xta(1,idx)]-el.c,[0,Xta(2,idx)],'r',...
            'DisplayName','True Anomaly Line');
        plot(Xta(1,idx)-el.c,Xta(2,idx),'or','MarkerSize',10,...
            'MarkerFaceColor','r','MarkerEdgeColor','r',...
            'DisplayName','Orbiting Body');
        text(Xta(1,idx)-el.c+fox,foy+Xta(2,idx),"B",'FontSize',fs);
        % Keplerian Egg and Intersection Point
        plot(xt(1,:)-el.c,xt(2,:),'k--',...
            'DisplayName','Keplerian Egg');
        plot(Px_res(ri(idx),idx)-el.c,Py_res(ri(idx),idx),...
            'ok','MarkerSize',10,...
            'MarkerFaceColor','k','MarkerEdgeColor','k',...
            'DisplayName','Intersection Point P');
        text(Px_res(ri(idx),idx)-el.c+fox,foy+Py_res(ri(idx),idx),"P",'FontSize',fs);
        for ki = 1:size(Px_res,1)
            lstr = "Quartic Solution Root " +string(ki);
            plot(Px_res(ki,idx)-el.c,Py_res(ki,idx),...
                'ok','MarkerSize',15,...
                'DisplayName', lstr);
            %plot(Px_res(ki,:)-el.c,Py_res(ki,:),':');
        end

        %plot(pt_tangent_xta(1,:)-el.c,pt_tangent_xta(2,:),'m:',...
        %    'DisplayName','Tangent Line to Orbital Conic');
        plot(pt_polar(1,:)-el.c,pt_polar(2,:),'r:',...
            'DisplayName','Polar Line to P wrt Orbital Conic');
        plot(H(1,idx)-el.c,H(2,idx),...
            'sk','MarkerSize',15,...
            'DisplayName', 'Harmonic Conjugate Point H');
        text(H(1,idx)-el.c+fox,foy+H(2,idx),"H",'FontSize',fs);
        %plot(pt_tangent_xma(1,:)-el.c,pt_tangent_xma(2,:),'k:',...
        %    'DisplayName','Tangent of Mean Anomaly To Orbit');
        %plot(pt_tangent_ama(1,:)-el.c,pt_tangent_xma(2,:),'k:',...
        %    'DisplayName','Tangent of Mean Anomaly To Auxiliary');

        hold off;
        grid on;
        grid minor;
        axis xy;
        view([0,90]);
        xlim(x_lims);
        ylim(y_lims);
        legend("Location","Northwest");
        title(sprintf('Keplerian Egg, e=%.3f, M=%.3f, rms\\_err=%.3f',...
            el.e,ma(idx),rms_err));
        xlabel('Perifocal X');
        ylabel('Perifocal Y');
        drawnow;
    end

    if ~isempty(fpre)
        fn = fpre + string(sprintf('quartic curve with solutions e%.3f M%.3f.png',...
            el.e,ma(idx)));
        saveas(gcf,fn);
    end

    getConicCenter(MQ1)
    MQ1
    MQ2

    k1 = boundary(X_MQ1(:,1),X_MQ1(:,2),1);
    k2 = boundary(X_MQ2(:,1),X_MQ2(:,2),1);

    l_polar_mq1 = MQ1*Xta([1,2,4],:);
    l_polar_mq2 = MQ2*Xta([1,2,4],:);

    figure(6);
    idxt = idx;
    %for idx = 1:numel(ma)

    pt_polar = paramPointsOnLine(l_polar(:,idx),...
        [-10,10],'2D');
    pt_polar_mq1 = paramPointsOnLine(l_polar_mq1(:,idx),...
        [-10,10],'2D');
    pt_polar_mq2 = paramPointsOnLine(l_polar_mq2(:,idx),...
        [-10,10],'2D');
    pt_tangent_xta = paramPointsOnLine(l_tangent_xta(:,idx),...
        [-10,10],'2D');
    pt_tangent_xma = paramPointsOnLine(l_tangent_xma(:,idx),...
        [-10,10],'2D');

    plot(X_MQ1(k1,1)-el.c,X_MQ1(k1,2),'g.','LineWidth',2);
    %plotConic(pinv(H)*MQ1*H,'g.');
    hold on;
    plot(X_MQ2(k2,1)-el.c,X_MQ2(k2,2),'c.','LineWidth',2);
    %plotConic(pinv(H)*MQ2*H,'g.');

    %plot(pt_tangent_xta(1,:)-el.c,pt_tangent_xta(2,:),...
    %    'm:','LineWidth',2);
    plot(pt_polar(1,:)-el.c,pt_polar(2,:),...
        'r:','LineWidth',2);
    plot(pt_polar_mq1(1,:)-el.c,pt_polar_mq1(2,:),...
        'g:','LineWidth',2);
    plot(pt_polar_mq2(1,:)-el.c,pt_polar_mq2(2,:),...
        'c:','LineWidth',2);
    %plot(pt_tangent_xma(1,:)-el.c,pt_tangent_xma(2,:),...
    %    'k:','LineWidth',2);

    plot([el.c, pt_pole_ea(1,idx)]-el.c,[0,pt_pole_ea(2,idx)],...
        'r--','LineWidth',2);
    plot(Xta(1,:)-el.c,Xta(2,:),...
        'r--','LineWidth',2);
    plot([el.c, Xta(1,idx)]-el.c,[0,Xta(2,idx)],...
        'r','LineWidth',2);
    plot([-el.d, -el.d]-el.c,[-1,1],...
        'k--','LineWidth',2);
    plot([el.d, el.d]-el.c,[-1,1],...
        'k--','LineWidth',2);
    plot(Aea(1,:)-el.c,Aea(2,:),...
        'b--','LineWidth',2);
    plot([0, Aea(1,idx)]-el.c,[0,Aea(2,idx)],...
        'b','LineWidth',2);
    plot([0, Ama(1,idx)]-el.c,[0,Ama(2,idx)],...
        'k','LineWidth',2);
    k = boundary(xt(1,:)',xt(2,:)');
    plot(xt(1,k)-el.c,xt(2,k),'k--','LineWidth',2);

    %plot(Xma(1,idx)-el.c,Xma(2,idx),...
    %    'sk','MarkerSize',15);
    plot(B1(1,idx)-el.c,B1(2,idx),...
        '^k','MarkerSize',15);
    plot(B2(1,idx)-el.c,B2(2,idx),...
        '^k','MarkerSize',15);
    plot(H(1,idx)-el.c,H(2,idx),...
        '^k','MarkerSize',15);
    plot(F(1)-el.c,F(2),...
        '^k','MarkerSize',15);
    plot(pt_pole_ea(1,idx)-el.c,pt_pole_ea(2,idx),...
        'sk','MarkerSize',15);
    plot(xt(1,idx)-el.c,xt(2,idx),'ok','MarkerSize',5);
    plot(Xta(1,idx)-el.c,Xta(2,idx),...
        'or','MarkerSize',10,...
        'MarkerFaceColor','r','MarkerEdgeColor','r');
    plot(Aea(1,idx)-el.c,Aea(2,idx),'ob','MarkerSize',5);
    for ki = 1:size(Px_res,1)
        plot(Px_res(ki,idx)-el.c,Py_res(ki,idx),...
            'ok','MarkerSize',15);
        %plot(Px_res(ki,:)-el.c,Py_res(ki,:),':');
    end
    plot(Px_res(ri(idx),idx)-el.c,Py_res(ri(idx),idx),...
        'ok','MarkerSize',10,...
        'MarkerFaceColor','k','MarkerEdgeColor','k');
    %plot(Xta(ri(idx),idx)-el.c,Py_res(ri(idx),idx),...
    %    'ok','MarkerSize',5,...
    %    'MarkerFaceColor','k','MarkerEdgeColor','k');
    hold off;
    grid on;
    grid minor;
    axis xy;
    view([0,90]);
    xlim(x_lims);
    ylim(y_lims);
    title(sprintf('Keplerian Egg, e=%.3f, M=%.3f, rms\\_err=%.3f',...
        el.e,ma(idx),rms_err));
    xlabel('Perifocal X');
    ylabel('Perifocal Y');
    drawnow;
    %end

    if ~isempty(fpre)
        fn = fpre + string(sprintf('component conics e%.3f M%.3f.png',...
            el.e,ma(idx)));
        saveas(gcf,fn);
    end

    fig = figure(7);
    plot_fig3_v8_4_corrected(el.e,ma(idx),fig);
    drawnow;
    if ~isempty(fpre)
        fn = fpre + "polar_ell_qp.png";
        saveas(gcf,fn);
    end
end

figure(8);
e1 = [.2,.5,.8];
for k = 1:numel(e1)
    subplot(1,numel(e1),k);
    a1 = 1;
    b1 = sqrt(1-e1(k).*e1(k));
    O1 = diag([1/a1/a1,1/b1/b1,-1]);
    X1ma = zeros(3,numel(ma));
    for i = 1:numel(ma)
        X1ma(:,i) = intersectQuadricAndLine(O1,...
            [0;0;1],Uma(:,i),'real','positive');
    end
    X1ma = X1ma ./ X1ma(3,:);
    plot(X1ma(1,:),X1ma(2,:));
    hold on;
    plot(0,0,'ok',...
        'MarkerFaceColor','k','MarkerEdgeColor','k',...
        'MarkerSize',10);
    plot(a1*e1(k),0,'hk',...
        'MarkerFaceColor','k','MarkerEdgeColor','k',...
        'MarkerSize',10);
    hold off;
    title(sprintf("e=%.1f",e1(k)));
    xlim([-1.2,1.2]);
    ylim([-1.2,1.2]);
    grid on;
    grid minor;
    axis square;
end
if ~isempty(fpre)
    fn = fpre + "stretched_eggs_matlab.png";
    saveas(gcf,fn);
end
drawnow;

Tz = T;
v = Tz{:,:};
Tz = T(:,any(abs(v) > 1E-6));
Tz.Properties.RowNames = string(ec);

if ~isempty(fpre)
    fn = fpre + string(sprintf('coefficients table.csv',...
        el.e,ma(idx)));
    writetable(Tz,fn,'WriteRowNames',true);

    fn = fpre + string(sprintf('coefficients table_full.csv',...
        el.e,ma(idx)));
    writetable(T,fn,'WriteRowNames',true);

    fn = fpre + string(sprintf('timing metrics table.csv',...
        el.e,ma(idx)));
    writetable(metrics,fn,'WriteRowNames',false);
end

drawnow;

end