function opt = cx_options_(opt, args, caller)
%CX_OPTIONS_  Read 'name', value pairs into the structure of defaults opt.

%   Licence: see the LICENSE file.

if mod(numel(args), 2) ~= 0
    error('cx:options', '%s: options must be given as ''name'', value pairs.', caller);
end
names = fieldnames(opt);
for i = 1:2:numel(args)
    name = args{i};
    if ~ischar(name) || isempty(name)
        error('cx:options', '%s: option names must be character vectors.', caller);
    end
    k = find(strcmpi(name, names));
    if isempty(k)
        error('cx:options', '%s: unknown option ''%s''.', caller, name);
    end
    opt.(names{k}) = args{i + 1};
end
end
