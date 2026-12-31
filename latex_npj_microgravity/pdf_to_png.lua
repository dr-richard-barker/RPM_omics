-- Pandoc Lua filter: replace .pdf figure paths with high-res .png siblings for Word (.docx) export
function Image(el)
  if el.src:match("%.pdf$") then
    local png_src = el.src:gsub("%.pdf$", ".png")
    local f = io.open(png_src, "r")
    if f then
      f:close()
      el.src = png_src
    end
  end
  return el
end
