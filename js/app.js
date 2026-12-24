// 操作画面。図は draw.js、位置の計算は primers.js が受け持つ。
{
  const $ = (id) => document.getElementById(id), T = MT.t;
  const paren = (s) => (MT.lang === "en" ? ` (${s})` : `（${s}）`);
  const MAIN = { mt: ["12S rRNA", "16S rRNA", "COI", "Cytb", "Control region"], cp: ["trnL intron", "rbcL", "matK", "trnH–psbA"], rdna: ["18S rRNA", "ITS1", "5.8S rRNA", "ITS2", "28S rRNA"], "16s": ["V1", "V2", "V3", "V4", "V5", "V6", "V7", "V8", "V9"] };
  const genomes = [...MT.GENOMES, ...MT.CPDNA, ...MT.RDNA, ...MT.PROK], own = [];
  const st = { g: genomes[0], hi: ["12S rRNA"], view: "ring", primers: ["MiFish-U"], noPrimer: false, at: 0 };
  const locus = (g = st.g) => g.locus || "mt";
  const single = () => locus() === "16s"; // 16S は短いので、全体図に primer も描く。拡大図はない
  // 別の DNA に切り替えたときのために、選んだものを覚えておく
  const kept = { cp: { g: MT.CPDNA[0], hi: ["trnL intron"], primers: ["trnL g / h"], noPrimer: false }, rdna: { g: MT.RDNA[0], hi: ["18S rRNA"], primers: ["TAReuk454FWD1 / TAReukREV3"], noPrimer: false }, "16s": { g: MT.PROK[0], hi: ["V4"], primers: ["515F / 806R"], noPrimer: false } };

  // 文字の幅はブラウザで測る。種類は draw.js の書体に合わせる
  const pen = document.createElement("canvas").getContext("2d");
  MT.measure = (s, size, bold) => {
    pen.font = `${bold ? 700 : 400} 100px ${MT.FONT}`;
    return (pen.measureText(s).width * size) / 100;
  };
  const el = (tag, props = {}, ...kids) => { const e = Object.assign(document.createElement(tag), props); e.append(...kids); return e; };
  const say = (s, id = "msg") => { $(id).textContent = s; };

  function taxa() {
    const groups = new Map();
    genomes.forEach((g, i) => {
      if (locus(g) !== locus()) return;
      if (!groups.has(g.group)) groups.set(g.group, el("optgroup", { label: T(g.group) }));
      groups.get(g.group).append(el("option", { value: i, textContent: g.ja ? T(g.ja) + paren(g.sp) : g.sp + paren(g.acc) }));
    });
    $("taxon").replaceChildren(...groups.values());
    $("taxon").value = genomes.indexOf(st.g);
  }

  // 1 つの種で同じ primer の検索を繰り返さない
  const cache = new Map();
  const find = (p) => {
    const key = `${st.g.acc}|${p.n}|${p.f}|${p.r}`;
    if (!cache.has(key)) cache.set(key, MT.findPrimer(st.g, p));
    return cache.get(key);
  };
  function usable(cl) {
    if (!single() && (!cl || cl.wide)) return [];
    return [...MT.PRIMERS.filter((p) => MT.isTarget(st.g, p)), ...own.filter((p) => p.locus === st.g.locus)].map((p) => ({ p, h: find(p) }))
      .filter(({ h }) => h && (single() || MT.inCluster(st.g, cl, h)));
  }

  const toggle = (n) => {
    st.hi = st.hi.includes(n) ? st.hi.filter((x) => x !== n) : [...st.hi, n];
    st.at = 0;
    draw();
  };
  const chip = (n) => {
    const b = el("button", { type: "button", onclick: () => toggle(n) }, el("i"), n);
    b.style.setProperty("--c", MT.color(n));
    b.dataset.chip = n;
    return b;
  };
  function regions() {
    const names = [...new Set(st.g.f.filter((x) => MT.isRegion(st.g, x)).map((x) => x.n))];
    const main = MAIN[locus()], more = names.filter((n) => !main.includes(n));
    $("main").replaceChildren(...main.map((n) => { const b = chip(n); b.disabled = !names.includes(n); return b; }));
    $("more").replaceChildren(...more.map(chip));
    $("morebox").hidden = !more.length;
    st.hi = st.hi.filter((n) => names.includes(n));
  }

  function current() {
    const cls = single() ? [] : MT.clusters(st.g, st.hi);
    st.at = Math.min(st.at, Math.max(0, cls.length - 1));
    const cl = cls[st.at], list = usable(cl);
    let shown = list.filter(({ p }) => st.primers.includes(p.n));
    if (!shown.length && list.length && !st.noPrimer) { st.primers = [list[0].p.n]; shown = [list[0]]; }
    return { cls, cl, list, shown: st.view === "zoom" || single() ? shown.slice(0, 4) : [] };
  }
  const options = (now) => ({
    view: single() ? "map" : st.view, hi: st.hi, cluster: now.cl, primers: now.shown.map(({ h }) => h), shape: $("shape").value,
    scale: +$("scale").value, trna: $("trna").checked, note: $("note").checked, bg: $("bg").value, credit: $("credit").checked ? MT.creditLine(st.g) : null,
  });

  function notes() {
    const g = st.g, out = [], count = {};
    for (const x of g.f) if (MT.isRegion(g, x)) count[x.n] = (count[x.n] || 0) + 1;
    if (locus() === "rdna") {
      const part = g.f.filter((x) => x.p).map((x) => x.n);
      if (part.length) out.push(T("この record では、{0} は一部だけです。", part.join(MT.lang === "ja" ? "、" : ", ")));
      if (g.lsu) out.push(T("この record では、28S rRNA は {0} と書かれています。", g.lsu));
      if (g.between) out.push(T("この record には ITS の注釈がないため、隣り合う rRNA 遺伝子の間を ITS としています。"));
      if (g.flip) out.push(T("この record は逆向きに登録されているため、18S rRNA が左になるように描いています。"));
      return out.join(" ");
    }
    if (single()) {
      const part = g.f.filter((x) => x.p).map((x) => x.n);
      if (part.length) out.push(T("この record では、{0} は一部だけです。", part.join(MT.lang === "ja" ? "、" : ", ")));
      if (g.crop) out.push(T("この record のうち、16S rRNA の部分だけを使っています。"));
      return out.join(" ");
    }
    if (locus() === "cp") {
      if (g.byPrimer) out.push(T("この record には trnL (UAA) の注釈がないため、trnL intron の範囲を primer c・d の位置から求めています。"));
      if (!g.ir.length) out.push(T("この record には、長い逆向き反復（IR）が見つかりませんでした。"));
    } else if (!g.mito) out.push(T("この record には、ミトコンドリアの配列という記載がありません。"));
    if (!g.circular) out.push(T("この record は環状と登録されていません。環の長さは record の長さで、ゲノム全体とは限りません。"));
    if (locus() === "mt" && !count["Control region"]) out.push(T("この record には Control region の注釈がありません。"));
    for (const n in count) if (count[n] > 1) out.push(T("この種では、{0} が{1}か所に分かれて注釈されています。", n, count[n]));
    return out.join(" ");
  }

  function draw() {
    const now = current(), one = single(), zoom = st.view === "zoom" && !one, rd = locus() === "rdna", { svg } = MT.draw(st.g, { ...options(now), live: true });
    $("fig").innerHTML = svg;
    say("");
    say("", "citemsg");
    $("fig").className = $("bg").value;
    const pic = $("fig").firstChild;
    pic.setAttribute("role", "img");
    pic.setAttribute("aria-label", (zoom ? T("{0} の拡大図", st.g.sp) : rd || one ? T("{0} の全体図", st.g.sp) : T("{0} の環状図", st.g.sp)) + (st.hi.length ? paren(T("{0} を強調", st.hi.join(", "))) : ""));
    document.querySelectorAll("[data-chip]").forEach((b) => b.setAttribute("aria-pressed", st.hi.includes(b.dataset.chip)));
    document.querySelectorAll("[data-view]").forEach((b) => b.setAttribute("aria-pressed", b.dataset.view === st.view));
    document.querySelectorAll("[data-locus]").forEach((b) => b.setAttribute("aria-pressed", b.dataset.locus === locus()));
    document.querySelector("[data-view=ring]").textContent = rd ? T("全体図") : T("環状図");
    $("viewbox").hidden = one;
    $("trnabox").hidden = rd || one;
    $("clear").hidden = !st.hi.length || zoom;
    $("shapebox").hidden = zoom;
    $("notebox").hidden = $("primerbox").hidden = !zoom && !one;
    $("tip").textContent = one ? T("図の可変領域をクリックしても選べます。") : !zoom ? T("図の遺伝子をクリックしても選べます。") : !st.hi.length ? T("拡大する領域を選んでください。") : now.cl?.wide ? T("選んだ範囲が広すぎるため拡大できません。領域を減らしてください。") : "";
    $("tip").hidden = !$("tip").textContent;
    $("warn").textContent = notes();

    // 離れた領域を選んだときは、どちらを拡大するかを選ぶ
    $("where").hidden = !zoom || now.cls.length < 2;
    $("where").replaceChildren(T("拡大する領域"), ...now.cls.map((c, i) => {
      const same = now.cls.filter((d) => d.names.join() === c.names.join()).length > 1;
      const b = el("button", { type: "button", textContent: c.names.join(" + ") + (same ? paren(`${c.s.toLocaleString("en-US")}–`) : ""), onclick: () => { st.at = i; draw(); } });
      b.setAttribute("aria-pressed", i === st.at);
      return b;
    }));

    const rows = now.list.map(({ p, h }) => {
      const on = now.shown.some((x) => x.p === p);
      const c = el("input", { type: "checkbox", checked: on, disabled: !on && now.shown.length >= 4, onchange: () => {
        const keep = now.shown.map((x) => x.p.n).filter((n) => n !== p.n);
        st.primers = on ? keep : [...keep, p.n];
        st.noPrimer = !st.primers.length;
        draw();
      } });
      return el("label", {}, c, el("span", {}, p.n, el("span", { textContent: p.ja ? T("対象：{0}、不一致 {1}・{2} 塩基", T(p.ja), h.mf, h.mr) : T("不一致 {0}・{1} 塩基", h.mf, h.mr) })));
    });
    $("primers").replaceChildren(...(rows.length ? rows : [el("p", { className: "hint", textContent: one || st.hi.length ? T("この領域に合う内蔵の primer はありません。") : T("先に領域を選んでください。") })]));
    const lang = $("citelang").value, cap = MT.caption(st.g, options(now), lang);
    $("cite").textContent = MT.creditText(st.g, now.shown.map(({ p }) => p), lang);
    $("cap").textContent = cap || T("拡大する領域を選ぶと、説明文ができます。");
    $("copycap").disabled = !cap;
  }

  function setGenome(g) {
    if (locus(g) !== locus()) {
      kept[locus()] = { g: st.g, hi: st.hi, primers: st.primers, noPrimer: st.noPrimer };
      Object.assign(st, kept[locus(g)]);
    }
    st.g = g;
    st.at = 0;
    regions();
    taxa();
    draw();
  }
  // DNA を切り替える。同じ種があればその種、なければ前に選んでいた種にする
  document.querySelectorAll("[data-locus]").forEach((b) => { b.onclick = () => {
    const to = b.dataset.locus;
    if (to !== locus()) setGenome(genomes.find((g) => locus(g) === to && g.sp === st.g.sp) || kept[to].g);
  }; });

  // 保存とコピー
  const output = () => MT.draw(st.g, options(current()));
  const name = (ext) => `${[st.g.sp, st.g.acc, ...st.hi, single() ? "map" : st.view === "zoom" ? "zoom" : locus() === "rdna" ? "map" : "ring"].join("_").replace(/[^\w.-]+/g, "-").slice(0, 120)}.${ext}`;
  function save(blob, file) {
    const a = el("a", { href: URL.createObjectURL(blob), download: file });
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 10000);
    say(T("{0} を保存しました。", file));
  }
  async function toPng() {
    const { svg, W, H } = output(), url = URL.createObjectURL(new Blob([svg], { type: "image/svg+xml" }));
    try {
      const img = new Image();
      img.src = url;
      await img.decode();
      const c = el("canvas", { width: W * 2.4, height: H * 2.4 });
      c.getContext("2d").drawImage(img, 0, 0, c.width, c.height);
      return await new Promise((ok, ng) => c.toBlob((b) => (b ? ok(b) : ng(new Error("toBlob"))), "image/png"));
    } finally { URL.revokeObjectURL(url); }
  }
  $("png").onclick = async () => { try { save(await toPng(), name("png")); } catch { say(T("PNG を作れませんでした。SVG の保存を試してください。")); } };
  $("svg").onclick = () => save(new Blob([output().svg], { type: "image/svg+xml" }), name("svg"));
  $("copy").onclick = async () => {
    try {
      await navigator.clipboard.write([new ClipboardItem({ "image/png": toPng() })]);
      say(T("画像をコピーしました。スライドに貼り付けられます。"));
    } catch { say(T("このブラウザでは画像をコピーできませんでした。「PNG を保存」を使ってください。")); }
  };
  const copyText = (from, done) => async () => {
    try { await navigator.clipboard.writeText($(from).textContent); say(done(), "citemsg"); }
    catch { getSelection().selectAllChildren($(from)); say(T("コピーできなかったので、文章を選択しました。Ctrl+C（Mac は ⌘C）でコピーしてください。"), "citemsg"); }
  };
  $("copycap").onclick = copyText("cap", () => T("説明文をコピーしました。"));
  $("copycite").onclick = copyText("cite", () => T("クレジットをコピーしました。"));
  $("terms").onclick = () => $("termsbox").showModal();
  $("closeterms").onclick = () => $("termsbox").close();
  $("termsbox").onclick = (e) => { if (e.target === $("termsbox")) $("termsbox").close(); }; // 外側を押しても閉じる

  // 入力
  $("taxon").onchange = () => setGenome(genomes[$("taxon").value]);
  $("clear").onclick = () => { st.hi = []; draw(); };
  document.querySelectorAll("[data-view]").forEach((b) => { b.onclick = () => { st.view = b.dataset.view; draw(); }; });
  for (const id of ["bg", "credit", "citelang", "scale", "shape", "trna", "note"]) $(id).onchange = draw;
  $("fig").onclick = (e) => { const t = e.target.closest("[data-n]"); if (t) toggle(t.dataset.n); };
  $("panel").onsubmit = (e) => e.preventDefault();
  $("load").onclick = async () => {
    const acc = $("acc").value.trim();
    if (!/^[A-Za-z]{1,6}_?\d+(\.\d+)?$/.test(acc)) return say(T("accession の形が違います。例：NC_002707"), "accmsg");
    $("load").disabled = true;
    say(T("NCBI から読み込んでいます…"), "accmsg");
    try {
      const g = { group: "読み込んだ種", date: new Date().toLocaleDateString("sv"), ...(await MT.fetchRecord(acc)) };
      const old = genomes.findIndex((x) => x.acc === g.acc);
      if (old < 0) genomes.push(g);
      setGenome(old < 0 ? g : genomes[old]);
      say(T("{0}を読み込みました。", g.sp + paren(g.acc)), "accmsg");
    } catch (e) { say(e instanceof TypeError ? T("NCBI につながりませんでした。ネットの接続を確かめてください。") : e.message, "accmsg"); }
    $("load").disabled = false;
  };
  $("acc").onkeydown = (e) => { if (e.key === "Enter" && !e.isComposing) { e.preventDefault(); $("load").click(); } };
  $("addp").onclick = () => {
    const p = { n: $("pn").value.trim() || `primer ${own.length + 1}`, f: MT.cleanPrimer($("pf").value), r: MT.cleanPrimer($("pr").value), locus: st.g.locus };
    const bad = MT.primerError(p.f) || MT.primerError(p.r);
    if (bad) return say(bad, "ownmsg");
    if ([...MT.PRIMERS, ...own].some((x) => x.n === p.n)) return say(T("同じ名前の primer があります。別の名前にしてください。"), "ownmsg");
    const h = find(p);
    if (!h && locus() === "cp") return say(T("マーカー領域とその前後 1,000 bp の中に、不一致が各5塩基以内で、向きの合う位置が見つかりませんでした。"), "ownmsg");
    if (!h) return say(T("この種の配列では、不一致が各5塩基以内で、向きの合う位置が見つかりませんでした。"), "ownmsg");
    own.push(p);
    // primer のある領域が選ばれていなければ、その領域を選ぶ(16S では、いつも全長が見えている)
    const mid = h.s + h.ins / 2 + h.lf, inside = (c) => MT.dist(c.s, Math.round(mid), st.g.L) < c.len;
    let cls = MT.clusters(st.g, st.hi);
    if (!single() && !cls.some(inside)) {
      const x = st.g.f.find((y) => MT.isRegion(st.g, y) && inside({ s: y.s, len: MT.span(y.s, y.e, st.g.L) }));
      if (x) { st.hi = [...st.hi, x.n]; cls = MT.clusters(st.g, st.hi); }
    }
    st.at = Math.max(0, cls.findIndex(inside));
    st.primers = [...st.primers.slice(-3), p.n];
    st.noPrimer = false;
    $("pn").value = $("pf").value = $("pr").value = "";
    draw();
    say(T("{0} を追加しました（primer を除いて {1} bp）。", p.n, h.ins), "ownmsg");
  };

  // 画面の言語。HTML に書いた日本語を覚えておき、切り替えるたびに置き換える
  const fixed = [];
  const walk = document.createTreeWalker(document.body, NodeFilter.SHOW_TEXT);
  while (walk.nextNode()) {
    const n = walk.currentNode, ja = n.data.trim();
    if (ja in MT.EN) fixed.push(() => { n.data = n.data.replace(/\S[\s\S]*\S|\S/, () => T(ja)); });
  }
  for (const a of ["placeholder", "aria-label", "title"]) document.querySelectorAll(`[${a}]`).forEach((e) => {
    const ja = e.getAttribute(a);
    if (ja in MT.EN) fixed.push(() => e.setAttribute(a, T(ja)));
  });
  function setLang(lang) {
    MT.lang = $("lang").value = $("citelang").value = lang;
    document.documentElement.lang = lang;
    fixed.forEach((f) => f());
    say("", "accmsg");
    say("", "ownmsg");
    taxa();
    draw();
  }
  $("lang").onchange = () => {
    try { localStorage.setItem("lang", $("lang").value); } catch {}
    setLang($("lang").value);
  };
  let saved = null;
  try { saved = localStorage.getItem("lang"); } catch {}
  regions();
  setLang(/^(ja|en)$/.test(saved) ? saved : /^ja/i.test(navigator.language) ? "ja" : "en");
}
