// Parts which every study can use: caption, plot, curves which draw themselves, labels.
import React from "react";
import {AbsoluteFill, Easing, interpolate, useCurrentFrame} from "remotion";

export const INK = "#191919";
export const SOFT = "#5c5c5c";
export const HILL = "#f47230";
export const YLD = "#257de0";
export const FREE = "#d3302f"; // fitted to notched tests only
export const BIAXIAL = "#6a4ce2";
export const REGION = "#c2185b";
export const ROLLING = "#0b8f5a";
export const FONT = "Inter, 'Noto Sans', 'DejaVu Sans', sans-serif";

/** 0 before `from`, 1 after `length` frames more. */
export const grow = (frame: number, from: number, length = 20) =>
  interpolate(frame, [from, from + length], [0, 1], {
    extrapolateLeft: "clamp",
    extrapolateRight: "clamp",
    easing: Easing.inOut(Easing.cubic),
  });

/** A page with the caption at the top. Later captions replace earlier ones. */
export const Page: React.FC<{captions: [number, string][]; children?: React.ReactNode; note?: string}> = ({captions, children, note}) => {
  const frame = useCurrentFrame();
  let now = 0;
  captions.forEach(([from], i) => (now = frame >= from ? i : now));
  return (
    <AbsoluteFill style={{background: "#ffffff", fontFamily: FONT, color: INK}}>
      {children}
      <div style={{position: "absolute", left: 90, right: 90, top: 62, fontSize: 50, fontWeight: 700, lineHeight: 1.2, opacity: grow(frame, captions[now][0], 10)}}>
        {captions[now][1]}
      </div>
      {note ? <div style={{position: "absolute", left: 90, bottom: 40, fontSize: 28, color: SOFT}}>{note}</div> : null}
    </AbsoluteFill>
  );
};

type Scale = {x: (v: number) => number; y: (v: number) => number};
const Axes = React.createContext<Scale>({x: (v) => v, y: (v) => v});

export const Plot: React.FC<{
  left: number; top: number; width: number; height: number;
  xs: [number, number]; ys: [number, number]; xticks: number[]; yticks: number[];
  title: string; xname?: string; xlabels?: string[]; children: React.ReactNode;
}> = ({left, top, width, height, xs, ys, xticks, yticks, title, xname, xlabels, children}) => {
  const x = (v: number) => ((v - xs[0]) / (xs[1] - xs[0])) * width;
  const y = (v: number) => height - ((v - ys[0]) / (ys[1] - ys[0])) * height;
  return (
    <svg style={{position: "absolute", left: left - 100, top: top - 70, overflow: "visible"}} width={width + 200} height={height + 190}>
      <g transform="translate(100 70)">
        <text x={0} y={-26} fontSize={34} fontWeight={700} fill={INK}>{title}</text>
        {yticks.map((v) => (
          <g key={v}>
            <line x1={0} x2={width} y1={y(v)} y2={y(v)} stroke="#e3e3e3" strokeWidth={2} />
            <text x={-14} y={y(v) + 9} fontSize={27} textAnchor="end" fill={SOFT}>{v}</text>
          </g>
        ))}
        {xticks.map((v, i) => (
          <text key={v} x={x(v)} y={height + 40} fontSize={27} textAnchor="middle" fill={SOFT}>{xlabels ? xlabels[i] : v}</text>
        ))}
        <line x1={0} x2={width} y1={height} y2={height} stroke="#9a9a9a" strokeWidth={2} />
        {xname ? <text x={width / 2} y={height + 86} fontSize={28} textAnchor="middle" fill={INK}>{xname}</text> : null}
        <Axes.Provider value={{x, y}}>{children}</Axes.Provider>
      </g>
    </svg>
  );
};

/** A curve which is drawn from left to right as `part` goes from 0 to 1. */
export const Curve: React.FC<{x: number[]; y: number[]; color: string; part: number; width?: number; dash?: string; opacity?: number}> = ({x, y, color, part, width = 7, dash, opacity = 1}) => {
  const at = React.useContext(Axes);
  if (part <= 0) return null;
  const end = part * (x.length - 1);
  const whole = Math.floor(end);
  const points = x.slice(0, whole + 1).map((v, i) => [v, y[i]]);
  if (whole < x.length - 1) {
    const f = end - whole;
    points.push([x[whole] + f * (x[whole + 1] - x[whole]), y[whole] + f * (y[whole + 1] - y[whole])]);
  }
  return <path d={"M" + points.map(([a, b]) => `${at.x(a)} ${at.y(b)}`).join("L")} fill="none" stroke={color} strokeWidth={width} strokeDasharray={dash} strokeLinecap="round" strokeLinejoin="round" opacity={opacity} />;
};

export const Band: React.FC<{x: number[]; low: number[]; high: number[]; color: string; opacity: number}> = ({x, low, high, color, opacity}) => {
  const at = React.useContext(Axes);
  const ring = [...x.map((v, i) => [v, high[i]]), ...x.map((v, i) => [v, low[i]]).reverse()];
  return <path d={"M" + ring.map(([a, b]) => `${at.x(a)} ${at.y(b)}`).join("L") + "Z"} fill={color} opacity={0.2 * opacity} />;
};

export const Dot: React.FC<{x: number; y: number; color: string; opacity?: number; size?: number; hollow?: boolean; diamond?: boolean}> = ({x, y, color, opacity = 1, size = 13, hollow, diamond}) => {
  const at = React.useContext(Axes);
  const style = {fill: hollow ? "white" : color, stroke: hollow ? color : "white", strokeWidth: 3, opacity};
  return diamond ? (
    <rect x={at.x(x) - size} y={at.y(y) - size} width={2 * size} height={2 * size} transform={`rotate(45 ${at.x(x)} ${at.y(y)})`} {...style} />
  ) : (
    <circle cx={at.x(x)} cy={at.y(y)} r={size} {...style} />
  );
};

export const Bar: React.FC<{x: number; y: number; width: number; color: string}> = ({x, y, width, color}) => {
  const at = React.useContext(Axes);
  return <rect x={at.x(x) - width / 2} y={at.y(y)} width={width} height={Math.max(0, at.y(0) - at.y(y))} fill={color} />;
};

export const Word: React.FC<{x: number; y: number; dx?: number; dy?: number; children: string; opacity?: number; anchor?: "start" | "middle" | "end"; size?: number; color?: string}> = ({x, y, dx = 0, dy = 0, children, opacity = 1, anchor = "start", size = 32, color = INK}) => {
  const at = React.useContext(Axes);
  return <text x={at.x(x) + dx} y={at.y(y) + dy} fontSize={size} fontWeight={600} textAnchor={anchor} fill={color} opacity={opacity}>{children}</text>;
};

export const Key: React.FC<{left: number; top: number; items: {color: string; name: string; diamond?: boolean; from?: number}[]}> = ({left, top, items}) => {
  const frame = useCurrentFrame();
  return (
    <div style={{position: "absolute", left, top, display: "flex", gap: 60, fontSize: 34}}>
      {items.map(({color, name, diamond, from = 0}) => (
        <div key={name} style={{display: "flex", alignItems: "center", gap: 16, opacity: grow(frame, from)}}>
          <div style={{width: diamond ? 20 : 54, height: diamond ? 20 : 8, borderRadius: diamond ? 0 : 4, background: color, transform: diamond ? "rotate(45deg)" : undefined}} />
          {name}
        </div>
      ))}
    </div>
  );
};

/** A label with a line to a point of a picture. Positions in pixels of the video. */
export const Label: React.FC<{at: [number, number]; to: [number, number]; text: string; opacity: number; color?: string}> = ({at, to, text, opacity, color = INK}) => (
  <div style={{position: "absolute", inset: 0, opacity}}>
    <svg width={1920} height={1080} style={{position: "absolute"}}>
      <line x1={at[0]} y1={at[1]} x2={to[0]} y2={to[1]} stroke={color} strokeWidth={3} />
      <circle cx={at[0]} cy={at[1]} r={7} fill={color} />
    </svg>
    <div style={{position: "absolute", left: to[0], top: to[1], transform: "translate(-50%, -50%)", background: "white", border: `3px solid ${color}`, borderRadius: 12, padding: "10px 20px", fontFamily: FONT, color: INK, fontSize: 33, fontWeight: 600, whiteSpace: "pre", textAlign: "center", lineHeight: 1.2}}>{text}</div>
  </div>
);
