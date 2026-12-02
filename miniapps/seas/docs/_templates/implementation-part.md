---
title: "<Part name>: implementation"
feature: <feature-folder>
kind: implementation
branch: <branch>
doc_revision: 1
updated: YYYY-MM-DD
---

# <Part name>: implementation

Part of the [<feature> feature](../README.md). Theory: [theory doc](../theory/<part>.md). Decisions: [decisions.md](../decisions.md) (entries D-xx).

**Code:** branch `<branch>`; code links are relative (same commit as this doc).

**What this part does:** <two or three sentences: the problem it solves and how>.

## 1. Workflow

![<caption>](../figures/<fig>.png)

1. <step, with the function that does it and the theory section behind it>

## 2. Deck keys

| Key | Default | Meaning |
|---|---|---|

## 3. Functions

### 3.1 `<Class::Function>`

[`<Symbol>` · `<file>:<line>`](<relative path to the file>#L<line>)

- <what it does>
- **In:** <inputs>. **Out:** <outputs>.
- Implements theory <T-equation numbers>.

```text
<pseudocode>
```

## 4. Tests and what they showed

| Test | What | Result | Source |
|---|---|---|---|

## 5. Open points

- <what is not measured or not decided, with where it will be settled>

## 6. Where it lives

- Commits, files, jobs, plans, references.
