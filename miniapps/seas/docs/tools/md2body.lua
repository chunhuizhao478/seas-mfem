-- md2body.lua: pandoc filter that turns a docs/ Markdown file into the HTML
-- body the project's report-pdf template (build.js) expects.
--   $...$   -> <m>...</m>   (inline math, KaTeX in build.js)
--   $$...$$ -> <M>...</M>   (display math)
--   image paths -> absolute, so the body can be built anywhere
--   relative code links (path#Lnn) -> GitHub links pinned to code_sha,
--     resolved from doc_path (both passed with -M by build_pdf.sh)
--   after the first H1: <p class="sub"> from the front matter
--     (branch, code commit, doc revision, date)

local input_dir = "."
if PANDOC_STATE and PANDOC_STATE.input_files and PANDOC_STATE.input_files[1] then
  input_dir = pandoc.path.directory(PANDOC_STATE.input_files[1])
end

local function esc(s)
  return (s:gsub("&", "&amp;"):gsub("<", "&lt;"):gsub(">", "&gt;"))
end

function Math(el)
  if el.mathtype == "DisplayMath" then
    return pandoc.RawInline("html", "<M>" .. el.text .. "</M>")
  end
  return pandoc.RawInline("html", "<m>" .. el.text .. "</m>")
end

local REPO_URL = "https://github.com/chunhuizhao478/seas-mfem/blob/"
local code_sha, doc_dir = nil, nil


local function resolve(dir, rel)
  local parts = {}
  for p in (dir .. "/" .. rel):gmatch("[^/]+") do
    if p == ".." then table.remove(parts) elseif p ~= "." then table.insert(parts, p) end
  end
  return table.concat(parts, "/")
end

local function pin_link(el)
  local path, line = el.target:match("^([^:#]+)#L(%d+)$")
  if path and code_sha and code_sha ~= "none" and doc_dir then
    el.target = REPO_URL .. code_sha .. "/" .. resolve(doc_dir, path) .. "#L" .. line
  end
  return el
end

function Image(el)
  if not el.src:match("^%a+://") and not el.src:match("^/") then
    el.src = pandoc.path.normalize(pandoc.path.join({ pandoc.system.get_working_directory(), input_dir, el.src }))
  end
  return el
end

function Pandoc(doc)
  local m = doc.meta
  -- links are pinned here, after the metadata is known
  if m.code_sha then code_sha = pandoc.utils.stringify(m.code_sha) end
  if m.doc_path then doc_dir = pandoc.path.directory(pandoc.utils.stringify(m.doc_path)) end
  doc = doc:walk({ Link = pin_link })
  local parts = {}
  if m.branch then table.insert(parts, "branch " .. pandoc.utils.stringify(m.branch)) end
  if m.code_sha and pandoc.utils.stringify(m.code_sha) ~= "none" then
    table.insert(parts, "code links at " .. pandoc.utils.stringify(m.code_sha):sub(1, 8))
  end
  local rev = m.doc_revision and ("revision " .. pandoc.utils.stringify(m.doc_revision)) or nil
  local date = m.updated and pandoc.utils.stringify(m.updated) or nil
  local tail = table.concat({ rev or "", date or "" }, rev and date and ", " or "")
  if tail ~= "" then table.insert(parts, tail) end
  local sub = pandoc.RawBlock("html", '<p class="sub">' .. esc(table.concat(parts, " · ")) .. "</p>")
  local out, done = {}, false
  for _, b in ipairs(doc.blocks) do
    table.insert(out, b)
    if not done and b.t == "Header" and b.level == 1 then
      table.insert(out, sub)
      done = true
    end
  end
  doc.blocks = out
  return doc
end
