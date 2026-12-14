function heat_panels(D, rowlab, collab, ttl, file)
% Grid of wavefield heatmaps with one shared colour scale. D is rows x cols of
% run_case results.
[nr,nc] = size(D);
vals = []; for k = 1:numel(D), vals = [vals; abs(D(k).heat.h_um(:))]; end %#ok<AGROW>
vals = sort(vals); cl = double(vals(round(0.995*numel(vals))));
asp = (max(D(1).heat.y)-min(D(1).heat.y))/10;
f = figure('Position',[50 50 min(330*nc,2400) (290*asp*nr)+120],'Visible','off');
tl = tiledlayout(nr,nc,'TileSpacing','compact','Padding','compact'); title(tl,ttl)
for i = 1:nr
    for j = 1:nc
        nexttile; H = D(i,j).heat;
        imagesc(H.x, H.y, H.h_um); set(gca,'YDir','normal'); axis equal tight
        clim([-cl cl]); colormap(redblue); hold on
        plot(0, H.ydrop, 'ko','MarkerFaceColor','k','MarkerSize',4)
        title(collab{j});
        if j==1, if isempty(rowlab{i}), ylabel('y/\lambda_F'); else, ylabel([rowlab{i} ':  y/\lambda_F']); end, end
        if i==nr, xlabel('(x - x_{drop})/\lambda_F'); end
    end
end
cb = colorbar; cb.Layout.Tile = 'east'; ylabel(cb,'h [\mum]')
exportgraphics(f, file,'Resolution',110); close(f)
end
