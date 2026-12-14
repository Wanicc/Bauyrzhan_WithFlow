function analyse_flow(testname, sub)
% Speed-vs-flow figure, heatmaps and table for a flow sweep (reads data/*.mat).
% sub (optional): subfolder of the test, e.g. 'from_rest' or 'wide_channel'.
% Cases without data (e.g. no uniform runs in wide_channel/) are left out.
if nargin < 2, sub = ''; end
here = fullfile(fileparts(fileparts(mfilename('fullpath'))), testname, sub);
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'..','analysis'));
fr = -1:0.25:1;
allnames = {'uniform','shear_centre','shear_offcentre'};
present = cellfun(@(n) exist(fullfile(here,'data',sprintf('%s_U%+.2f.mat',n,0)),'file')==2, allnames);
names = allnames(present);
nc = numel(names);
for c = 1:nc
    for k = 1:numel(fr)
        D(c,k) = load_run(fullfile(here,'data',sprintf('%s_U%+.2f.mat',names{c},fr(k)))); %#ok<AGROW>
    end
end
labels = cell(1,nc);
for c = 1:nc
    switch names{c}
        case 'uniform',         labels{c} = 'uniform flow';
        case 'shear_centre',    labels{c} = sprintf('parabolic (w = %g \\lambda_F), y_0 = 0', D(c,1).cfg.w_ch);
        case 'shear_offcentre', labels{c} = sprintf('parabolic (w = %g \\lambda_F), y_0 = %g \\lambda_F', D(c,1).cfg.w_ch, D(c,1).cfg.y0);
    end
end
% flow speeds as used in the runs (U0 = free walking speed of test 1 when the sweep started)
Uf = arrayfun(@(r) r.cfg.Uc_mms, D(1,:));
U0 = Uf(end);
f = figure('Position',[50 50 450*nc+100 800],'Visible','off'); tl = tiledlayout(2,nc,'TileSpacing','compact');
title(tl, sprintf('steady walking speed vs flow speed, \\alpha = %.2f, U_0 = %.2f mm/s (x: stopped at y = \\pm(w - 0.5))', D(1,1).cfg.alpha_air, U0))
for c = 1:nc
    stp = logical([D(c,:).stopped_at_wall]);
    nexttile(c); hold on
    h1 = plot(Uf, Uf+U0, 'k--'); plot(Uf, Uf-U0, 'k--');
    h2 = plot(Uf, [D(c,:).U_drop], 'k:');
    h3 = errorbar(Uf, [D(c,:).ux_lab], [D(c,:).ux_std], 'o-','LineWidth',1.3);
    u = [D(c,:).ux_lab]; plot(Uf(stp), u(stp), 'rx','MarkerSize',14,'LineWidth',2)
    title(labels{c}); ylabel('lab velocity u_x [mm/s]'); grid on
    if c==1, legend([h1 h2 h3],{'U_c \pm U_0','flow at drop','drop'},'Location','northwest'); end
    nexttile(c+nc); hold on
    yline(U0,'k--'); yline(-U0,'k--')
    urel = [D(c,:).ux_rel];
    g1 = errorbar(Uf, urel, [D(c,:).ux_std], 'o-','LineWidth',1.3);
    % total speed relative to the flow, |(u_x - U, u_y)|, signed by the walking direction
    g2 = plot(Uf, sign(urel).*hypot(urel,[D(c,:).uy]), 's','MarkerSize',8);
    plot(Uf(stp), urel(stp), 'rx','MarkerSize',14,'LineWidth',2)
    xlabel('flow speed U_c [mm/s]'); ylabel('velocity relative to the flow [mm/s]'); grid on
    if c==1, legend([g1 g2],{'u_x - U(y_{drop})','\pm|u - U| (incl. u_y)'},'Location','east'); end
end
exportgraphics(f, fullfile(here,'figures','speed_vs_flow.png'),'Resolution',130); close(f)
collab = arrayfun(@(x) sprintf('U_c/U_0 = %+.2f',x), fr,'uni',0);
for c = 1:nc
    heat_panels(D(c,1:5), {''}, collab(1:5), [labels{c} ', flow against +x'], ...
        fullfile(here,'figures',['heatmaps_' names{c} '_negflow.png']));
    heat_panels(D(c,5:9), {''}, collab(5:9), [labels{c} ', flow along +x'], ...
        fullfile(here,'figures',['heatmaps_' names{c} '_posflow.png']));
end
fid = fopen(fullfile(here,'results.csv'),'w');
fprintf(fid,'case,w_ch,y0,Uc_over_U0,Uc_mm_s,u_lab,U_at_drop,u_rel,u_std,u_y,speed_rel,impacts_per_TF,phase_mod_pi,y_end_lambdaF,t_end_TF,stopped_at_wall\n');
for c = 1:nc
    for k = 1:numel(fr)
        r = D(c,k);
        fprintf(fid,'%s,%g,%g,%.2f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.2f,%.0f,%d\n', names{c}, r.cfg.w_ch, r.cfg.y0, fr(k), Uf(k), ...
            r.ux_lab, r.U_drop, r.ux_rel, r.ux_std, r.uy, hypot(r.ux_rel,r.uy), r.impacts_per_TF, r.Phi_mean_modpi, r.y(end), r.tend, r.stopped_at_wall);
    end
end
fclose(fid);
end
