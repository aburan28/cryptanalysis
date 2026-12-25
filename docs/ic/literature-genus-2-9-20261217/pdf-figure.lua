function Image(el)
  if FORMAT == "latex" and el.src == "scope-and-exponents.svg" then
    el.src = "scope-and-exponents.pdf"
  end
  return el
end
