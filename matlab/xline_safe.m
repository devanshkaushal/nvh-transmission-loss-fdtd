function xline_safe(x, label)
%XLINE_SAFE  Vertical marker line (xline on R2018b+, fallback otherwise).
yl = ylim; plot([x x], yl, 'k-.', 'LineWidth', 1); text(x, yl(1) + 0.92*diff(yl), ['  ' label]);
end
