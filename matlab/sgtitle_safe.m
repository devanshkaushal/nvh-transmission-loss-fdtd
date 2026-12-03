function sgtitle_safe(s)
%SGTITLE_SAFE  Figure super-title that also works on older MATLAB / Octave.
if exist('sgtitle','file') || exist('sgtitle','builtin'), sgtitle(s);
else, annotation('textbox',[0 0.95 1 0.05],'String',s,'EdgeColor','none', ...
        'HorizontalAlignment','center','FontWeight','bold'); end
end
