function image(ax, img, ttl)
%IMAGE A camera image with a colorbar.
    imagesc(ax, img);
    axis(ax, 'image');
    colorbar(ax);
    title(ax, ttl);
    xlabel(ax, 'camera column (y)'); ylabel(ax, 'camera row (x)');
end
