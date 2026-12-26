// The DC04 study with Yld2000-2D. Storyboard: studies/dc04/storyboard.md. Numbers and pictures
// come from scripts/overview/dc04.py and setup_model.py, in public/.
import React from "react";
import {AbsoluteFill, Img, staticFile, useCurrentFrame} from "remotion";
import {TransitionSeries, linearTiming} from "@remotion/transitions";
import {fade} from "@remotion/transitions/fade";
import numbers from "../public/numbers.json";
import places from "../public/setup/anchors.json";
import {Band, Bar, Curve, Dot, HILL, INK, Key, Label, Page, Plot, REGION, SOFT, YLD, grow} from "./kit";

const data = numbers as any;
const real = data.sets.real;
const best = {hill: real["hill half all"], yld: real["yld half all"]};
const angles: number[] = data.angles;
const COLOR = {hill: HILL, yld: YLD};
const TURN = 120; // frames of the turn of the setup, at most 5 s
const SHOWN: [string, string, string][] = [["30-1", "30°", "#00a888"], ["45-3", "45°", "#6a4ce2"], ["60-1", "60°", "#b8860b"]];

const Question = () => {
  const f = useCurrentFrame();
  const big = {position: "absolute" as const, left: 140, right: 140};
  return (
    <AbsoluteFill style={{background: "white", fontFamily: "Inter, 'Noto Sans', sans-serif", color: INK}}>
      <div style={{...big, top: 250, fontSize: 84, fontWeight: 800, lineHeight: 1.15}}>Pull a sheet of steel, and it depends on the direction how it yields and how it thins.</div>
      <div style={{...big, top: 640, fontSize: 54, lineHeight: 1.35, opacity: grow(f, 45)}}>Can a few tests on notched specimens show this for all directions?</div>
      <div style={{...big, top: 850, fontSize: 36, color: SOFT, opacity: grow(f, 75)}}>DC04 steel, real tests. Two material models: Hill48 and Yld2000-2D.</div>
    </AbsoluteFill>
  );
};

const Setup = () => {
  const f = useCurrentFrame();
  const k = Math.min(TURN - 1, f);
  const spot = (name: string): [number, number] => {
    const [x, y] = (places as any).frames[k][name];
    return [x * 1920, y * 1080];
  };
  const by = (name: string, dx: number, dy: number): [number, number] => [spot(name)[0] + dx, spot(name)[1] + dy];
  return (
    <AbsoluteFill>
      <Img src={staticFile(`setup/frame_${String(k + 1).padStart(4, "0")}.png`)} style={{position: "absolute", width: 1920, height: 1080}} />
      <div style={{position: "absolute", left: 0, top: 0, width: 1920, height: 140, background: "white", opacity: 0.93}} />
      <Label at={spot("specimen")} to={by("specimen", 360, 0)} text={"Notched specimen"} opacity={grow(f, 112)} />
      <Label at={spot("straight")} to={by("straight", 330, -150)} text={"Camera, straight"} opacity={grow(f, 130)} />
      <Label at={spot("across")} to={by("across", -430, -40)} text={"Camera, 11.6° across"} opacity={grow(f, 145)} />
      <Caption captions={[[0, "A machine pulls a notched sheet, and two cameras watch it"], [200, "From the images we get the strain in 17,000 points."]]} />
      <Note text="3D model, to scale from the calibration of the cameras. The machine is simplified." />
    </AbsoluteFill>
  );
};

const Caption: React.FC<{captions: [number, string][]}> = ({captions}) => {
  const f = useCurrentFrame();
  const [from, text] = [...captions].reverse().find(([at]) => f >= at) ?? captions[0];
  return <div style={{position: "absolute", left: 90, right: 90, top: 50, fontFamily: "Inter, 'Noto Sans', sans-serif", fontSize: 50, fontWeight: 700, color: INK, opacity: grow(f, from, 10)}}>{text}</div>;
};
const Note: React.FC<{text: string}> = ({text}) => <div style={{position: "absolute", left: 60, bottom: 34, padding: "8px 18px", borderRadius: 10, background: "rgba(255,255,255,0.85)", fontFamily: "Inter, 'Noto Sans', sans-serif", fontSize: 28, color: SOFT}}>{text}</div>;

const Strain = () => {
  const f = useCurrentFrame();
  const part = Math.min(1, Math.max(0, (f - 20) / 200));
  const picture = Math.round(part * 179);
  return (
    <Page captions={[[0, "Seven tests: the pull is 30, 45 or 60° from the rolling direction"], [215, "Close to the notches, the sheet stretches by about 12%"]]} note="Measured strain on the deformed specimen, not magnified. One of the tests at each angle is shown.">
      <Img src={staticFile(`strain/${String(picture).padStart(4, "0")}.jpg`)} style={{position: "absolute", left: 60, top: 215, width: 1800}} />
      {SHOWN.map(([, name, color], i) => (
        <div key={name} style={{position: "absolute", left: 60 + 300 + 622 * i - 70, top: 168, width: 140, textAlign: "center", fontSize: 40, fontWeight: 700, color}}>{name}</div>
      ))}
      <div style={{position: "absolute", left: 1330, top: 700, width: 440, fontSize: 28, color: INK}}>
        Strain along the pull
        <div style={{height: 28, marginTop: 10, background: "linear-gradient(90deg,#440154,#3b528b,#21918c,#5ec962,#fde725)"}} />
        <div style={{display: "flex", justifyContent: "space-between", color: SOFT}}><span>0%</span><span>8%</span><span>16%</span></div>
      </div>
      <Plot left={180} top={690} width={1020} height={210} xs={[0, 1.3]} ys={[0, 16]} xticks={[0, 0.25, 0.5, 0.75, 1, 1.25]} yticks={[0, 5, 10, 15]} title="Force, kN" xname="Lengthening of the measured region, mm">
        {SHOWN.map(([test, , color]) => <Curve key={test} x={[0, ...data.tests[test].longer]} y={[0, ...data.tests[test].force]} color={color} part={part} width={5} />)}
      </Plot>
    </Page>
  );
};

/** What the r-value is: two strips, seen from the front and from the edge. */
const Meaning = () => {
  const f = useCurrentFrame();
  const p = grow(f, 30, 70);
  const strip = (x: number, across: number, through: number, name: string, text: string, from: number) => {
    const w = 230 * (1 - across * p), t = 90 * (1 - through * p), h = 380 * (1 + 0.25 * p);
    return (
      <g transform={`translate(${x} 560)`}>
        <rect x={-w / 2 - 110} y={-h / 2} width={w} height={h} fill="#c9d1da" stroke={INK} strokeWidth={4} />
        <rect x={150 - t / 2} y={-h / 2} width={t} height={h} fill="#8b97a5" stroke={INK} strokeWidth={4} />
        <text x={-110} y={300} fontSize={30} fill={SOFT} textAnchor="middle">front</text>
        <text x={150} y={300} fontSize={30} fill={SOFT} textAnchor="middle">edge</text>
        <text x={20} y={370} fontSize={46} fontWeight={700} textAnchor="middle" fill={INK} opacity={grow(f, from)}>{name}</text>
        <text x={20} y={422} fontSize={36} textAnchor="middle" fill={INK} opacity={grow(f, from)}>{text}</text>
      </g>
    );
  };
  return (
    <Page captions={[[0, "The r-value: does the sheet get narrower, or thinner?"]]} note="Sketch, magnified">
      <svg width={1920} height={1080} style={{position: "absolute"}}>
        {strip(520, 0.2, 0.2, "r = 1", "equally narrower and thinner", 60)}
        {strip(1360, 0.27, 0.13, "r = 2", "mostly narrower, better for forming", 80)}
      </svg>
    </Page>
  );
};

const Compare: React.FC<{shown: [("hill" | "yld"), number][]; tensile: number; sets?: number; others?: number}> = ({shown, tensile, sets = 9999, others = 9999}) => {
  const f = useCurrentFrame();
  const plot = (key: "r_all" | "stress5", points: number[][], left: number, title: string, ys: [number, number], yticks: number[]) => (
    <Plot left={left} top={330} width={740} height={520} xs={[-4, 94]} ys={ys} xticks={[0, 15, 30, 45, 60, 75, 90]} yticks={yticks} title={title} xname="Angle to the rolling direction, degrees">
      {shown.map(([m]) => {
        const both = ["set1", "set2"].map((s) => real[`${m} half ${s}`][key] as number[]);
        return <Band key={m} x={angles} low={both[0].map((v, i) => Math.min(v, both[1][i]))} high={both[0].map((v, i) => Math.max(v, both[1][i]))} color={COLOR[m]} opacity={grow(f, sets)} />;
      })}
      {shown.map(([m, from]) => <Curve key={m} x={angles} y={(best as any)[m][key]} color={COLOR[m]} part={grow(f, from, 45)} />)}
      {["yld second at the limit all", "yld second all"].map((k) => <Curve key={k} x={angles} y={real[k][key]} color={YLD} part={grow(f, others, 40)} width={4} dash="14 14" />)}
      {[0, 45, 90].map((a, i) => <Dot key={a} x={a} y={points[i].reduce((p, q) => p + q) / points[i].length} color={INK} diamond opacity={grow(f, tensile + 6 * i)} />)}
    </Plot>
  );
  return (
    <>
      {plot("r_all", data.dogbones.r_each, 170, "r-value", [0.8, 3], [1, 1.5, 2, 2.5, 3])}
      {plot("stress5", data.dogbones.at5, 1090, "Stress at 5% plastic strain, MPa", [265, 325], [270, 280, 290, 300, 310, 320])}
    </>
  );
};

const Hill = () => (
  <Page captions={[[0, "Separate tensile tests show the target"], [80, "Hill48 cannot follow it: its r-value stays almost flat"]]} note="Tensile tests were not used in any fit.">
    <Key left={170} top={200} items={[{color: INK, name: "Tensile tests", diamond: true}, {color: HILL, name: "Hill48, from the notched tests", from: 80}]} />
    <Compare shown={[["hill", 90]]} tensile={12} />
  </Page>
);

const Yld = () => (
  <Page captions={[[0, "Yld2000-2D has more parameters, and finds the peak of the stress"], [140, "But r at 45° is too high, in every repeat"], [250, "At 0 and 90° other solutions fit as well: r is not fixed there"]]} note="Bands: two fits without a common test. Dashed: other solutions for the same tests.">
    <Key left={170} top={200} items={[{color: INK, name: "Tensile tests", diamond: true}, {color: HILL, name: "Hill48"}, {color: YLD, name: "Yld2000-2D"}]} />
    <Compare shown={[["hill", -100], ["yld", 25]]} tensile={-60} sets={100} others={250} />
  </Page>
);

const Notch = () => {
  const f = useCurrentFrame();
  const tests = Object.entries(data.notch.tests as Record<string, {r: number}>).filter(([t]) => !data.tests[t].bent);
  const at: Record<string, number> = {"30": 0, "45": 1, "60": 2};
  return (
    <Page captions={[[0, "Is the model wrong? We read r from the strain at the notch"], [120, "It is high there as well, although no model was fitted"], [225, "Two DIC programs agree. We do not know the cause yet."]]} note="Scale from simulated tests with a known r-value. Each dot is one real test.">
      <Key left={170} top={215} items={[{color: INK, name: "From tensile and bulge tests"}, {color: YLD, name: "Yld2000-2D, notched tests", from: 90}, {color: REGION, name: "Strain at the notch", from: 50}]} />
      <Plot left={170} top={360} width={1560} height={500} xs={[-0.5, 2.5]} ys={[1, 2.4]} xticks={[0, 1, 2]} xlabels={["30°", "45°", "60°"]} yticks={[1, 1.5, 2]} title="r-value in the direction of the pull">
        {[30, 45, 60].map((a, i) => {
          const j = angles.indexOf(a);
          return (
            <g key={a}>
              <Curve x={[i - 0.36, i + 0.36]} y={[data.truth.r_all[j], data.truth.r_all[j]]} color={INK} part={grow(f, 12)} />
              <Curve x={[i - 0.36, i + 0.36]} y={[best.yld.r_all[j], best.yld.r_all[j]]} color={YLD} part={grow(f, 90)} />
            </g>
          );
        })}
        {tests.map(([t, v], i) => <Dot key={t} x={at[t.slice(0, 2)] + 0.13 * (Number(t.slice(-1)) - 2.5)} y={v.r} color={REGION} size={16} opacity={grow(f, 50 + 5 * i)} />)}
      </Plot>
    </Page>
  );
};

const Predict = () => {
  const f = useCurrentFrame();
  const cases: [string, string][] = [["45+60", "30"], ["30+60", "45"], ["30+45", "60"]];
  const unseen = (row: any, left: string) => Object.entries(row.force_rms as Record<string, number>).filter(([t]) => t.slice(3, 5) === left && !data.tests[t.slice(3)].bent).map(([, v]) => v);
  const mean = (v: number[]) => v.reduce((a, b) => a + b) / v.length;
  return (
    <Page captions={[[0, "Can two angles predict the force at the third one?"], [130, "Yld2000-2D is worse here. More parameters need more tests."]]} note="Bars: mean of the unseen tests. Dots: single tests.">
      <Key left={170} top={200} items={[{color: HILL, name: "Hill48"}, {color: YLD, name: "Yld2000-2D"}]} />
      <Plot left={170} top={340} width={1560} height={520} xs={[-0.5, 2.5]} ys={[0, 12]} xticks={[0, 1, 2]} xlabels={cases.map(([, l]) => `${l}° not used in the fit`)} yticks={[0, 2, 4, 6, 8, 10, 12]} title="Force error of the unseen tests, %">
        {cases.map(([group, left], i) => (["hill", "yld"] as const).map((m, j) => {
          const v = unseen(real[`${m} half ${group}`], left);
          const x = i + (j ? 0.17 : -0.17);
          const p = grow(f, 20 + 25 * i, 30);
          return (
            <g key={m + group}>
              <Bar x={x} y={mean(v) * p} width={130} color={COLOR[m]} />
              {v.map((e, k) => <Dot key={k} x={x + 0.03 * (k - 1)} y={e} color={INK} size={9} opacity={grow(f, 50 + 25 * i)} />)}
            </g>
          );
        }))}
      </Plot>
    </Page>
  );
};

const End = () => {
  const f = useCurrentFrame();
  const lines: [string, string, string][] = [
    ["Hill48", "good stress, but its r-value hardly depends on the direction", HILL],
    ["Yld2000-2D", "finds the peak of the stress, but its r-value at 45° is too high", YLD],
    ["Open", "why r is higher than in tensile tests, and what r is at 0 and 90°", INK],
  ];
  return (
    <Page captions={[[0, "What we learned from seven notched tests"]]} note="OpenVFM. One steel, two or three repeats of each angle. No independent proof of the r-value.">
      {lines.map(([head, text, color], i) => (
        <div key={head} style={{position: "absolute", left: 150, right: 120, top: 270 + 210 * i, opacity: grow(f, 20 + 40 * i)}}>
          <div style={{fontSize: 58, fontWeight: 800, color}}>{head}</div>
          <div style={{fontSize: 46, marginTop: 8}}>{text}</div>
        </div>
      ))}
    </Page>
  );
};

const FADE = 15;
const SCENES: [React.FC, number][] = [[Question, 180], [Setup, 330], [Strain, 330], [Meaning, 210], [Hill, 270], [Yld, 390], [Notch, 360], [Predict, 300], [End, 270]];
export const LENGTH = SCENES.reduce((n, [, d]) => n + d, 0) - FADE * (SCENES.length - 1);

export const Overview = () => (
  <TransitionSeries>
    {SCENES.flatMap(([Scene, length], i) => [
      ...(i ? [<TransitionSeries.Transition key={`t${i}`} presentation={fade()} timing={linearTiming({durationInFrames: FADE})} />] : []),
      <TransitionSeries.Sequence key={i} durationInFrames={length}><Scene /></TransitionSeries.Sequence>,
    ])}
  </TransitionSeries>
);
