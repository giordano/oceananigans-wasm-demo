# Syntax highlighting of the page's Julia snippets at build time, with Julia's own parser
using JuliaSyntaxHighlighting: JuliaSyntaxHighlighting

# JuliaSyntaxHighlighting's faces, as the page's CSS classes; faces not listed stay plain
const CLASSES = Dict(:julia_comment => "c", :julia_keyword => "k", :julia_macro => "m",
                     :julia_funcdef => "fd", :julia_funcall => "f", :julia_type => "t",
                     :julia_number => "n", :julia_symbol => "n", :julia_string => "s",
                     :julia_string_delim => "s", :julia_char => "s", :julia_char_delim => "s",
                     :julia_operator => "o", :julia_typedec => "o", :julia_assignment => "o",
                     :julia_comparator => "o")

unescape_html(s) = replace(s, "&lt;" => "<", "&gt;" => ">", "&quot;" => "\"", "&amp;" => "&")
escape_html(s) = replace(s, "&" => "&amp;", "<" => "&lt;", ">" => "&gt;")

# Julia code as HTML, with each highlighted token in a <span> of its class
function highlight_julia(code::AbstractString)
    highlighted = JuliaSyntaxHighlighting.highlight(code)
    class = fill("", ncodeunits(code))
    # longest first, so that a token nested in another keeps its own class
    for a in sort(Base.annotations(highlighted); by = a -> -length(a.region))
        a.label === :face && haskey(CLASSES, a.value) && (class[a.region] .= CLASSES[a.value])
    end
    # JuliaSyntaxHighlighting leaves qualified macro calls, such as `Module.@name`, plain
    for m in eachmatch(r"@[\p{L}_][\p{L}\p{N}_!]*", code)
        region = m.offset:m.offset+ncodeunits(m.match)-1
        all(isempty, class[region]) && (class[region] .= "m")
    end
    io = IOBuffer()
    current = ""
    for i in eachindex(code)
        if class[i] != current
            isempty(current) || print(io, "</span>")
            isempty(class[i]) || print(io, "<span class=\"", class[i], "\">")
            current = class[i]
        end
        print(io, escape_html(string(code[i])))
    end
    isempty(current) || print(io, "</span>")
    return String(take!(io))
end

# Highlights the contents of every <pre class="julia"> in `page`
function highlight_julia_blocks(page)
    open, close = "<pre class=\"julia\">", "</pre>"
    return replace(page, Regex(open * "(.*?)" * close, "s") =>
                         block -> open * highlight_julia(unescape_html(chopprefix(chopsuffix(block, close), open))) * close)
end
