// Offline verification of the immutable shared presentation core for this kit.
import {createHash} from "node:crypto";
import {readFileSync} from "node:fs";
const root=new URL("../../",import.meta.url);
const pin=readFileSync(new URL("labs-shared.lock",root),"utf8").trim();
if(pin!=="9d7ae57dbe66eebc378b047d45fde490d8616c27")throw new Error("Unsupported shared UI release pin: "+pin);
const manifest=JSON.parse(readFileSync(new URL("labs/shared-ui/core-manifest.json",root),"utf8"));
if(manifest.schema!==1||manifest.release!=="presentation-core-v1"||Object.keys(manifest.files).length!==19)throw new Error("Unexpected shared UI core manifest");
for(const [name,expected] of Object.entries(manifest.files)){
 if(!/^[a-z0-9.-]+$/.test(name)||!/^[0-9a-f]{64}$/.test(expected))throw new Error("Invalid shared UI manifest");
 const actual=createHash("sha256").update(readFileSync(new URL("labs/shared-ui/vendor/"+name,root))).digest("hex");
 if(actual!==expected)throw new Error("Shared UI core hash mismatch: "+name);
}
console.log("Shared UI core: 19 immutable vendor files verified at "+pin);
