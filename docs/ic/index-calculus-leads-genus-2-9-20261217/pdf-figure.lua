function Image(el)
  if FORMAT == "latex" and el.src == "lead-map.svg" then
    el.src = "lead-map.pdf"
  end
  return el
end
