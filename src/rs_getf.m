function v = rs_getf(s, name, dflt)
%RS_GETF Значение поля структуры с подстановкой по умолчанию.
if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
    v = s.(name);
else
    v = dflt;
end
end
