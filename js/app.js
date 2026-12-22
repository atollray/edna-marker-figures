// 操作画面。図は draw.js、位置の計算は primers.js が受け持つ。
{
  const $ = (id) => document.getElementById(id);
  const MAIN = ["12S rRNA", "16S rRNA", "COI", "Cytb", "Control region"];
  const genomes = [...MT.GENOMES], own = [];
  const st = { g: genomes[0], hi: ["12S rRNA"], view: "ring", primers: ["MiFish-U"], noPrimer: false, at: 0 };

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
      if (!groups.has(g.group)) groups.set(g.group, el("optgroup", { label: g.group }));
      groups.get(g.group).append(el("option", { value: i, textContent: g.ja ? `${g.ja}（${g.sp}）` : `${g.sp}（${g.acc}）` }));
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
    if (!cl || cl.wide) return [];
    return [...MT.PRIMERS.filter((p) => MT.isTarget(st.g, p)), ...own].map((p) => ({ p, h: find(p) }))
      .filter(({ h }) => h && MT.dist(cl.s, h.s, st.g.L) + h.ins / 2 < cl.len);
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
    const names = [...new Set(st.g.f.filter((x) => x.k !== "tRNA").map((x) => x.n))];
    $("main").replaceChildren(...MAIN.map((n) => { const b = chip(n); b.disabled = !names.includes(n); return b; }));
    $("more").replaceChildren(...names.filter((n) => !MAIN.includes(n)).map(chip));
    st.hi = st.hi.filter((n) => names.includes(n));
  }

  function current() {
    const cls = MT.clusters(st.g, st.hi);
    st.at = Math.min(st.at, Math.max(0, cls.length - 1));
    const cl = cls[st.at], list = usable(cl);
    let shown = list.filter(({ p }) => st.primers.includes(p.n));
    if (!shown.length && list.length && !st.noPrimer) { st.primers = [list[0].p.n]; shown = [list[0]]; }
    return { cls, cl, list, shown: st.view === "zoom" ? shown.slice(0, 4) : [] };
  }
  const options = (now) => ({
    view: st.view, hi: st.hi, cluster: now.cl, primers: now.shown.map(({ h }) => h), shape: $("shape").value,
    scale: +$("scale").value, trna: $("trna").checked, note: $("note").checked, bg: $("bg").value, credit: $("credit").checked ? MT.creditLine(st.g) : null,
  });

  function notes() {
    const g = st.g, out = [], count = {};
    for (const x of g.f) if (x.k !== "tRNA") count[x.n] = (count[x.n] || 0) + 1;
    if (!g.mito) out.push("この record には、ミトコンドリアの配列という記載がありません。");
    if (!g.circular) out.push("この record は環状と登録されていません。環の長さは record の長さで、ゲノム全体とは限りません。");
    if (!count["Control region"]) out.push("この record には Control region の注釈がありません。");
    for (const n in count) if (count[n] > 1) out.push(`この種では、${n} が${count[n]}か所に分かれて注釈されています。`);
    return out.join(" ");
  }

  function draw() {
    const now = current(), zoom = st.view === "zoom", { svg } = MT.draw(st.g, { ...options(now), live: true });
    $("fig").innerHTML = svg;
    say("");
    say("", "citemsg");
    $("fig").className = $("bg").value;
    const pic = $("fig").firstChild;
    pic.setAttribute("role", "img");
    pic.setAttribute("aria-label", `${st.g.sp} の${zoom ? "拡大図" : "環状図"}${st.hi.length ? `。${st.hi.join("、")} を強調` : ""}`);
    document.querySelectorAll("[data-chip]").forEach((b) => b.setAttribute("aria-pressed", st.hi.includes(b.dataset.chip)));
    document.querySelectorAll("[data-view]").forEach((b) => b.setAttribute("aria-pressed", b.dataset.view === st.view));
    $("clear").hidden = !st.hi.length || zoom;
    $("shapebox").hidden = zoom;
    $("notebox").hidden = !zoom;
    $("primerbox").hidden = !zoom;
    $("tip").textContent = !zoom ? "図の遺伝子をクリックしても選べます。" : !st.hi.length ? "拡大する領域を選んでください。" : now.cl?.wide ? "選んだ範囲が広すぎるため拡大できません。領域を減らしてください。" : "";
    $("tip").hidden = !$("tip").textContent;
    $("warn").textContent = notes();

    // 離れた領域を選んだときは、どちらを拡大するかを選ぶ
    $("where").hidden = !zoom || now.cls.length < 2;
    $("where").replaceChildren("拡大する領域", ...now.cls.map((c, i) => {
      const same = now.cls.filter((d) => d.names.join() === c.names.join()).length > 1;
      const b = el("button", { type: "button", textContent: c.names.join(" + ") + (same ? `（${c.s.toLocaleString("en-US")}〜）` : ""), onclick: () => { st.at = i; draw(); } });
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
      return el("label", {}, c, el("span", {}, p.n, el("span", { textContent: `${p.ja ? `対象：${p.ja}、` : ""}不一致 ${h.mf}・${h.mr} 塩基` })));
    });
    $("primers").replaceChildren(...(rows.length ? rows : [el("p", { className: "hint", textContent: st.hi.length ? "この領域に合う内蔵の primer はありません。" : "先に領域を選んでください。" })]));
    const lang = $("citelang").value, cap = MT.caption(st.g, options(now), lang);
    $("cite").textContent = MT.creditText(st.g, now.shown.map(({ p }) => p), lang);
    $("cap").textContent = cap ? cap + (lang === "ja" ? "" : " ") + $("cite").textContent : "拡大する領域を選ぶと、説明文ができます。";
    $("copycap").disabled = !cap;
  }

  function setGenome(g) { st.g = g; st.at = 0; regions(); taxa(); draw(); }

  // 保存とコピー
  const output = () => MT.draw(st.g, options(current()));
  const name = (ext) => `${[st.g.sp, st.g.acc, ...st.hi, st.view === "zoom" ? "zoom" : "ring"].join("_").replace(/[^\w.-]+/g, "-").slice(0, 120)}.${ext}`;
  function save(blob, file) {
    const a = el("a", { href: URL.createObjectURL(blob), download: file });
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 10000);
    say(`${file} を保存しました。`);
  }
  async function toPng() {
    const { svg, W, H } = output(), url = URL.createObjectURL(new Blob([svg], { type: "image/svg+xml" }));
    try {
      const img = new Image();
      img.src = url;
      await img.decode();
      const c = el("canvas", { width: W * 2.4, height: H * 2.4 });
      c.getContext("2d").drawImage(img, 0, 0, c.width, c.height);
      return await new Promise((ok, ng) => c.toBlob((b) => (b ? ok(b) : ng(new Error("PNG を作れませんでした。"))), "image/png"));
    } finally { URL.revokeObjectURL(url); }
  }
  $("png").onclick = async () => { try { save(await toPng(), name("png")); } catch { say("PNG を作れませんでした。SVG の保存を試してください。"); } };
  $("svg").onclick = () => save(new Blob([output().svg], { type: "image/svg+xml" }), name("svg"));
  $("copy").onclick = async () => {
    try {
      await navigator.clipboard.write([new ClipboardItem({ "image/png": toPng() })]);
      say("画像をコピーしました。スライドに貼り付けられます。");
    } catch { say("このブラウザでは画像をコピーできませんでした。「PNG を保存」を使ってください。"); }
  };
  const copyText = (from, what) => async () => {
    try { await navigator.clipboard.writeText($(from).textContent); say(`${what}をコピーしました。`, "citemsg"); }
    catch { getSelection().selectAllChildren($(from)); say("コピーできなかったので、文章を選択しました。Ctrl+C（Mac は ⌘C）でコピーしてください。", "citemsg"); }
  };
  $("copycap").onclick = copyText("cap", "図の説明文");
  $("copycite").onclick = copyText("cite", "クレジット");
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
    if (!/^[A-Za-z]{1,6}_?\d+(\.\d+)?$/.test(acc)) return say("accession の形が違います。例：NC_002707", "accmsg");
    $("load").disabled = true;
    say("NCBI から読み込んでいます…", "accmsg");
    try {
      const g = { group: "読み込んだ種", date: new Date().toLocaleDateString("sv"), ...(await MT.fetchRecord(acc)) };
      const old = genomes.findIndex((x) => x.acc === g.acc);
      if (old < 0) genomes.push(g);
      setGenome(old < 0 ? g : genomes[old]);
      say(`${g.sp}（${g.acc}）を読み込みました。`, "accmsg");
    } catch (e) { say(e instanceof TypeError ? "NCBI につながりませんでした。ネットの接続を確かめてください。" : e.message, "accmsg"); }
    $("load").disabled = false;
  };
  $("acc").onkeydown = (e) => { if (e.key === "Enter" && !e.isComposing) { e.preventDefault(); $("load").click(); } };
  $("addp").onclick = () => {
    const p = { n: $("pn").value.trim() || `primer ${own.length + 1}`, f: MT.cleanPrimer($("pf").value), r: MT.cleanPrimer($("pr").value) };
    const bad = MT.primerError(p.f) || MT.primerError(p.r);
    if (bad) return say(bad, "ownmsg");
    if ([...MT.PRIMERS, ...own].some((x) => x.n === p.n)) return say("同じ名前の primer があります。別の名前にしてください。", "ownmsg");
    const h = find(p);
    if (!h) return say("この種の配列では、不一致が各5塩基以内で、向きの合う位置が見つかりませんでした。", "ownmsg");
    own.push(p);
    // primer のある領域が選ばれていなければ、その領域を選ぶ
    const mid = h.s + h.ins / 2 + h.lf, inside = (c) => MT.dist(c.s, Math.round(mid), st.g.L) < c.len;
    let cls = MT.clusters(st.g, st.hi);
    if (!cls.some(inside)) {
      const x = st.g.f.find((y) => y.k !== "tRNA" && inside({ s: y.s, len: MT.span(y.s, y.e, st.g.L) }));
      if (x) { st.hi = [...st.hi, x.n]; cls = MT.clusters(st.g, st.hi); }
    }
    st.at = Math.max(0, cls.findIndex(inside));
    st.primers = [...st.primers.slice(-3), p.n];
    st.noPrimer = false;
    $("pn").value = $("pf").value = $("pr").value = "";
    draw();
    say(`${p.n} を追加しました（primer を除いて ${h.ins} bp）。`, "ownmsg");
  };

  regions(); taxa(); draw();
}
