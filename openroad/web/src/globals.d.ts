// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

// The globals leaflet-global.js and vendor-globals.js set.

import type * as Leaflet from 'leaflet';
import type * as Netlistsvg from 'netlistsvg';
import type * as ThreeSubset from './three-subset.js';

declare global {
    const L: typeof Leaflet;
    // var, so that globalThis and window have them as properties too.
    var THREE: typeof ThreeSubset;
    var netlistsvg: typeof Netlistsvg;
    var openroadSkin: string;

    interface Window {
        __lastSchematic: unknown;
    }
}

export {};
